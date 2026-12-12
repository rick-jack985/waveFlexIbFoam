/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Note
    Modified for waveFlexIbFoam by Yuan Gao, Xuchen Liu, Jing Yuan (2026).

\*---------------------------------------------------------------------------*/

#if OPENFOAM != 1912
#include "fvCFD.H"
#include "interDyMIbFluid.H"
#include "volFields.H"
#include "fvm.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "addToRunTimeSelectionTable.H"
#include "findRefCell.H"
#include "adjustPhi.H"
#include "zeroGradientFvPatchFields.H"
#include "fixedValueFvPatchFields.H"

#include "immersedBoundaryFvPatch.H"
#include "immersedBoundaryAdjustPhi.H"
#include "ibActivePhaseFlux.H"
#include "ibMaskRemap.H"
#include "ibTurbulenceSupport.H"
#include "ibFreshPressure.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fluidModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(interDyMIbFluid, 0);
addToRunTimeSelectionTable(physicsModel, interDyMIbFluid, fluid);
addToRunTimeSelectionTable(fluidModel, interDyMIbFluid, dictionary);


// * * * * * * * * * * * * * * * Private Members * * * * * * * * * * * * * * //


#ifndef OPENFOAMFOUNDATION
void interDyMIbFluid::correctPhi
(
    pimpleControl& pimple,
    const label pdRefCell,
    const scalar pdRefValue
)
{
    fluidModel::continuityErrs();

    // Note: we should store pcorrTypes
    wordList pcorrTypes
    (
        pd_.boundaryField().size(),
        zeroGradientFvPatchScalarField::typeName
    );

    for (label i = 0; i < pd_.boundaryField().size(); i++)
    {
        if (pd_.boundaryField()[i].fixesValue())
        {
            pcorrTypes[i] = fixedValueFvPatchScalarField::typeName;
        }
    }

    volScalarField pcorr
    (
        IOobject
        (
            "pcorr",
            runTime().timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh(),
        dimensionedScalar("pcorr", pd_.dimensions(), 0.0),
        pcorrTypes
    );

    dimensionedScalar rAUf
    (
        "(1|A(U))",
        dimTime/rho_.dimensions(),
        runTime().deltaT().value()
    );

    //phi() = (fvc::interpolate(U()) & mesh().Sf());
    immersedBoundaryAdjustPhi(phi(), U());
    adjustPhi(phi(), U(), pcorr);

#ifdef OPENFOAMESIORFOUNDATION
    mesh().setFluxRequired(pcorr.name());
#else
    mesh().schemesDict().setFluxRequired(pcorr.name());
#endif

    while (pimple.correctNonOrthogonal())
    {
        fvScalarMatrix pcorrEqn
        (
            fvm::laplacian(rAUf, pcorr) == fvc::div(phi())
        );

        pcorrEqn.setReference(pdRefCell, pdRefValue);
        pcorrEqn.solve();

        if (pimple.finalNonOrthogonalIter())
        {
            phi() -= pcorrEqn.flux();

            if
            (
                debug::optimisationSwitchFromDict
                (
                    "immersedBoundaryEnforceWallFlux",
                    1
                )
            )
            {
                immersedBoundaryAdjustPhi(phi(), U());
            }
        }
    }

    fluidModel::continuityErrs();

    // Courant number
    fluidModel::CourantNo();

    // Recalculate rhoPhi from rho
    rhoPhi_ = fvc::interpolate(rho_)*phi();
}


// Speed variant: the active-phase flux projection depends only on phi and the
// active mask, neither of which changes between alpha sub-cycles, so it is
// solved once per fluid evolve and reused by the remaining sub-cycles.
static autoPtr<surfaceScalarField> ibCachedPhasePhi;
static autoPtr<surfaceScalarField> ibCachedPhaseMask;

void interDyMIbFluid::solveAlphaEqnSubCycle(const pimpleControl& pimple,surfaceScalarField faceIbMask,volScalarField cellIbMask)
{
    ibCachedPhasePhi.clear();
    ibCachedPhaseMask.clear();

    const label nAlphaCorr
    (
        readLabel(pimple.dict().lookup("nAlphaCorr"))
    );

    const label nAlphaSubCycles
    (
        readLabel(pimple.dict().lookup("nAlphaSubCycles"))
    );

    if (nAlphaSubCycles > 1)
    {
        const dimensionedScalar totalDeltaT = runTime().deltaT();
        surfaceScalarField rhoPhiSum(0.0*rhoPhi_);

        for
        (
            subCycle<volScalarField> alphaSubCycle(alpha1_, nAlphaSubCycles);
            !(++alphaSubCycle).end();
        )
        {
            solveAlphaEqn(nAlphaCorr,faceIbMask,cellIbMask);
            rhoPhiSum += (runTime().deltaT()/totalDeltaT)*rhoPhi_;
        }

        rhoPhi_ = rhoPhiSum;
    }
    else
    {
        solveAlphaEqn(nAlphaCorr,faceIbMask,cellIbMask);
    }
    ibCachedPhasePhi.clear();
    ibCachedPhaseMask.clear();

#ifdef OPENFOAMESIORFOUNDATION
    mixture_.correct();
#else
    interface_.correct();
#endif
    rho_ == alpha1_*rho1_ + (scalar(1) - alpha1_)*rho2_;
#ifndef OPENFOAMESIORFOUNDATION
    twoPhaseProperties_.correct();
#endif
}


// Bounded MULES VOF phase advection using projected active-region fluxes and
// solid-face masking, followed by consistent two-phase mass-flux construction.
void interDyMIbFluid::solveAlphaEqn(const label nAlphaCorr,surfaceScalarField faceIbMask,volScalarField cellIbMask)
{
    const word alphaScheme("div(phi,alpha)");
    const word alpharScheme("div(phirb,alpha)");

    // Transport alpha with a flux that is identically zero across every
    // live/dead immersed-boundary face.  phi is relative to the moving mesh
    // here, so this is the required zero relative phase flux at the solid.
    surfaceScalarField phaseMask("phaseMask",faceIbMask);
    surfaceScalarField phasePhi("phasePhi",phi());
    if(runTime().controlDict().lookupOrDefault<Switch>("ibConservativeAlphaTransport", true))
    {
        if(ibCachedPhasePhi.valid())
        {
            phasePhi=ibCachedPhasePhi();
            phaseMask=ibCachedPhaseMask();
        }
        else
        {
            ibProjectActivePhaseFlux(phasePhi,phaseMask,alpha1_,pd_);
            ibCachedPhasePhi.reset(new surfaceScalarField("ibCachedPhasePhi",phasePhi));
            ibCachedPhaseMask.reset(new surfaceScalarField("ibCachedPhaseMask",phaseMask));
        }
    }
    else
        phasePhi*=phaseMask;

    surfaceScalarField phic(mag(phasePhi/mesh().magSf()));

    phic = min(interface_.cAlpha()*phic, max(phic));
    surfaceScalarField phir(phic*interface_.nHatf());

    for (int aCorr=0; aCorr<nAlphaCorr; aCorr++)
    {
        surfaceScalarField phiAlpha
        (
            fvc::flux
            (
                phasePhi,
                alpha1_,
                alphaScheme
            )
          + fvc::flux
            (
                -fvc::flux(-phir, scalar(1) - alpha1_, alpharScheme),
                alpha1_,
                alpharScheme
            )
        );

        // The mask is applied explicitly as well as through phasePhi so both
        // advective and interface-compression contributions obey no-through
        // transport at the immersed solid.
        phiAlpha *= phaseMask;
        MULES::explicitSolve(alpha1_, phasePhi, phiAlpha, 1, 0);

        // Keep density and phase-separated donor selection within physical bounds
        // immediately after MULES before updating mixture properties and mass flux.
        alpha1_.max(0);
        alpha1_.min(1);

        // Use the bounded phase flux in the momentum equation.  Replacing
        // this with interpolate(rho)*phi is not conservative at the water-air
        // interface and destabilises the PISO corrections at high density ratio.
        rhoPhi_ =
            phiAlpha*(rho1_ - rho2_)
          + phasePhi*rho2_;
    }

    Info<< "Liquid phase volume fraction = "
        << alpha1_.weightedAverage(mesh().V()).value()
        << "  Min(alpha1) = " << min(alpha1_).value()
        << "  Max(alpha1) = " << max(alpha1_).value()
        << endl;
}


tmp<fvVectorMatrix> interDyMIbFluid::solveUEqn(pimpleControl& pimple)
{
    const surfaceScalarField muEff
    (
        "muEff",
#ifdef OPENFOAMESIORFOUNDATION
        mixture_.muf()
#else
        twoPhaseProperties_.muf()
#endif
      + fvc::interpolate(rho_*turbulence_().nut())
    );

    tmp<fvVectorMatrix> tUEqn
    (
        new fvVectorMatrix
        (
            fvm::ddt(rho_, U())
          + fvm::div(rhoPhi_, U())
          - fvm::laplacian(muEff, U())
          - (fvc::grad(U()) & fvc::grad(muEff))
        )
    );
#ifdef OPENFOAMESIORFOUNDATION
    fvVectorMatrix& UEqn = tUEqn.ref();
#else
    fvVectorMatrix& UEqn = tUEqn();
#endif

    UEqn.relax();

    if (pimple.momentumPredictor())
    {
        solve
        (
            UEqn
         ==
          - gh_*fvc::grad(rho_)
          - fvc::grad(pd_)
            /*UEqn
         ==
            fvc::reconstruct
            (
                (
#ifdef OPENFOAMESIORFOUNDATION
                    fvc::interpolate(mixture_.sigmaK())*fvc::snGrad(alpha1_)
#else
                    fvc::interpolate(interface_.sigmaK())*fvc::snGrad(alpha1_)
#endif
                  - ghf_*fvc::snGrad(rho_)
                  - fvc::snGrad(pd_)
                )*mesh().magSf()
            )*/
        );
    }

    return tUEqn;
}


void interDyMIbFluid::solvePEqn
(
    pimpleControl& pimple,
    fvVectorMatrix& UEqn,
    const label pdRefCell,
    const scalar pdRefValue
)
{
    const volScalarField rUA(1.0/UEqn.A());
    const surfaceScalarField rUAf(fvc::interpolate(rUA));

    U() = rUA*UEqn.H();

    const surfaceScalarField phiU
    (
        "phiU", (fvc::interpolate(U()) & mesh().Sf())
    );

    if (pd_.needReference())
    {
        adjustPhi(phi(), U(), pd_);
    }

    phi() = phiU +
         (
#ifdef OPENFOAMESIORFOUNDATION
        fvc::interpolate(mixture_.sigmaK())*fvc::snGrad(alpha1_)
#else
        fvc::interpolate(interface_.sigmaK())*fvc::snGrad(alpha1_)
#endif
      - ghf_*fvc::snGrad(rho_)
    )*rUAf*mesh().magSf();

   immersedBoundaryAdjustPhi(phi(), U());
   adjustPhi(phi(), U(), pd_);
    while (pimple.correctNonOrthogonal())
    {
        fvScalarMatrix pdEqn
        (
            fvm::laplacian(rUAf, pd_) == fvc::div(phi())
        );

        pdEqn.setReference(pdRefCell, pdRefValue);

        pdEqn.solve
        (
#ifdef OPENFOAMESIORFOUNDATION
            mesh().solver(pd_.select(pimple.finalInnerIter()))
#else
            mesh().solutionDict().solver(pd_.select(pimple.finalInnerIter()))
#endif
        );

        if (pimple.finalNonOrthogonalIter())
        {
            phi() -= pdEqn.flux();

            if
            (
                debug::optimisationSwitchFromDict
                (
                    "immersedBoundaryEnforceWallFlux",
                    1
                )
            )
            {
                immersedBoundaryAdjustPhi(phi(), U());
            }
        }
    }
    pd_.relax();
    U() += rUA*fvc::reconstruct((phi() - phiU)/rUAf);
    U().correctBoundaryConditions();

    fluidModel::continuityErrs();

    // Make the fluxes relative to the mesh motion
    fvc::makeRelative(phi(), U());
}
#endif

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

interDyMIbFluid::interDyMIbFluid
(
    Time& runTime,
    const word& region
)
:
    fluidModel(typeName, runTime, region)
#ifndef OPENFOAMFOUNDATION
    ,
    pd_
    (
        IOobject
        (
            "pd",
            runTime.timeName(),
            mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh()
    ),
#ifdef OPENFOAMESIORFOUNDATION
    mixture_(U(), phi()),
    alpha1_(mixture_.alpha1()),
    rho1_(mixture_.rho1()),
    rho2_(mixture_.rho2()),
#else
    alpha1_
    (
        IOobject
        (
            "alpha1",
            runTime.timeName(),
            mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh()
    ),
    twoPhaseProperties_(U(), phi(), "alpha1"),
    interface_(alpha1_, U(), twoPhaseProperties_),
    rho1_(twoPhaseProperties_.rho1()),
    rho2_(twoPhaseProperties_.rho2()),
#endif
    rho_
    (
        IOobject
        (
            "rho",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT
        ),
        alpha1_*rho1_ + (scalar(1) - alpha1_)*rho2_,
        alpha1_.boundaryField().types()
    ),
    rhoPhi_
    (
        IOobject
        (
            "rho*phi",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        rho1_*phi()
    ),
    gh_("gh", g() & mesh().C()),
    ghf_("gh", g() & mesh().Cf()),

    fluidTrialTimeIndex_(-1),
    phaseMaskStepStart_(mesh().nCells(),1),
    phaseMaskLatest_(mesh().nCells(),1),
    phasePhysicalOld_(),rhoPhysicalOld_(),velocityPhysicalOld_(),
    kPhysicalOld_(),omegaPhysicalOld_(),nutPhysicalOld_(),

    pdRefCell_(0),
    pdRefValue_(0.0),
    pRefValue_(0.0),
    turbulence_
    (
#ifdef OPENFOAMESIORFOUNDATION
        incompressible::turbulenceModel::New(U(), phi(), mixture_)
#else
        incompressible::turbulenceModel::New(U(), phi(), twoPhaseProperties_)
#endif
    )
#endif
{
    UisRequired();

#ifndef OPENFOAMFOUNDATION
    // Reset p dimensions
    Info<< "Resetting the dimensions of p" << endl;
    p().dimensions().reset(dimPressure);
    pd_.correctBoundaryConditions();
    p() = pd_ + rho_*gh_;
    p().correctBoundaryConditions();

    // Allocate the phase and density histories before the first phase update.
    // The partitioned FSI loop re-solves one physical time step several times.
    alpha1_.oldTime();

    // Allocate the density history before the first phase update.  The
    // partitioned FSI loop may call evolve() several times at one time index;
    // its transient term must always refer to the accepted previous step.
    rho_.oldTime();

    if(runTime.controlDict().lookupOrDefault<Switch>("ibConservativeMaskRemap", true))
    {
        IOobject io("cellIbMaskExt",runTime.timeName(),mesh(),IOobject::READ_IF_PRESENT,IOobject::NO_WRITE,false);
        if(io.headerOk()){volScalarField mask(io,mesh());phaseMaskLatest_=mask.internalField();}
        else
            forAll(mesh().boundary(),p)if(isA<immersedBoundaryFvPatch>(mesh().boundary()[p]))
                phaseMaskLatest_*=refCast<const immersedBoundaryFvPatch>(mesh().boundary()[p]).gammaExt().internalField();
        phaseMaskStepStart_=phaseMaskLatest_;
    }

    //setRefCell(p(), fluidProperties(), pdRefCell_, pdRefValue_);
    setRefCell(pd_, fluidModel::pimple().dict(), pdRefCell_, pdRefValue_);
#ifdef OPENFOAMESIORFOUNDATION
    mesh().setFluxRequired(pd_.name());
    mesh().setFluxRequired(alpha1_.name());
#else
    mesh().schemesDict().setFluxRequired(pd_.name());
    mesh().schemesDict().setFluxRequired(alpha1_.name());
#endif

    /*if (pd_.needReference())
    {
        pRefValue_ = readScalar(pimple().dict().lookup("pRefValue"));

        p() += dimensionedScalar
        (
            "p",
            p().dimensions(),
            pRefValue_ - getRefCellValue(p(), pdRefCell_)
        );
    }*/
#endif

    
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

tmp<vectorField> interDyMIbFluid::patchViscousForce(const label patchID) const
{
    tmp<vectorField> tvF
    (
        new vectorField(mesh().boundary()[patchID].size(), vector::zero)
    );

#ifndef OPENFOAMFOUNDATION

#ifdef OPENFOAMESIORFOUNDATION
    tvF.ref() =
#else
    tvF() =
#endif
        (
            mesh().boundary()[patchID].nf()
          & (-turbulence_->devReff()().boundaryField()[patchID])
        );
#else
    notImplemented("Not yet implemented for this version of OpenFOAM/FOAM");
#endif

    return tvF;
}


tmp<scalarField> interDyMIbFluid::patchPressureForce(const label patchID) const
{
    tmp<scalarField> tpF
    (
        new scalarField(mesh().boundary()[patchID].size(), 0)
    );

#ifdef OPENFOAMESIORFOUNDATION
    tpF.ref() = p().boundaryField()[patchID];
#else
    tpF() = p().boundaryField()[patchID];
#endif

    return tpF;
}


// Advance one partitioned trial fluid solve: restore accepted old-time state,
// update immersed-boundary masks, conservatively remap cell transitions, seed
// fresh cells, and solve the coupled VOF-momentum-pressure system.
bool interDyMIbFluid::evolve()
{
#ifndef OPENFOAMFOUNDATION
    Info<< "Evolving fluid model: " << this->type() << endl;

    const Time& runTime = fluidModel::runTime();
    dynamicFvMesh& mesh = fluidModel::mesh();

    // A partitioned FSI correction is not a new physical time step.  Preserve
    // the accepted state on the first trial and restore it before every later
    // trial at the same time index.  In particular, store rho before the phase
    // update, whose forced assignment deliberately bypasses old-time storage.
    if (fluidTrialTimeIndex_ != runTime.timeIndex())
    {
        if (fluidTrialTimeIndex_ < 0)
        {
            phaseMaskLatest_ = scalarField(mesh.nCells(), 1.0);
            forAll(mesh.boundary(), p)
            {
                if (isA<immersedBoundaryFvPatch>(mesh.boundary()[p]))
                {
                    phaseMaskLatest_ *=
                        refCast<const immersedBoundaryFvPatch>
                        (
                            mesh.boundary()[p]
                        ).gammaExt().internalField();
                }
            }
        }

        fluidTrialTimeIndex_ = runTime.timeIndex();
        U().storeOldTimes();
        phi().storeOldTimes();
        pd_.storeOldTimes();
        alpha1_.storeOldTimes();
        rho_.storeOldTimes();

        if (mesh.foundObject<volScalarField>("k"))
        {
            volScalarField& kFld =
                const_cast<volScalarField&>
                (
                    mesh.lookupObject<volScalarField>("k")
                );
            kFld.storeOldTimes();
            kPhysicalOld_.reset
            (
                new volScalarField
                (
                    IOobject
                    (
                        "ibPhysicalKOld",
                        runTime.timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        false
                    ),
                    kFld.nOldTimes() > 0 ? kFld.oldTime() : kFld
                )
            );
        }

        if (mesh.foundObject<volScalarField>("omega"))
        {
            volScalarField& omegaFld =
                const_cast<volScalarField&>
                (
                    mesh.lookupObject<volScalarField>("omega")
                );
            omegaFld.storeOldTimes();
            omegaPhysicalOld_.reset
            (
                new volScalarField
                (
                    IOobject
                    (
                        "ibPhysicalOmegaOld",
                        runTime.timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        false
                    ),
                    omegaFld.nOldTimes() > 0 ? omegaFld.oldTime() : omegaFld
                )
            );
        }

        if (mesh.foundObject<volScalarField>("nut"))
        {
            volScalarField& nutFld =
                const_cast<volScalarField&>
                (
                    mesh.lookupObject<volScalarField>("nut")
                );
            nutFld.storeOldTimes();
            nutPhysicalOld_.reset
            (
                new volScalarField
                (
                    IOobject
                    (
                        "ibPhysicalNutOld",
                        runTime.timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        false
                    ),
                    nutFld.nOldTimes() > 0 ? nutFld.oldTime() : nutFld
                )
            );
        }

        if(runTime.controlDict().lookupOrDefault<Switch>("ibConservativeMaskRemap", true))
        {
            phaseMaskStepStart_=phaseMaskLatest_;
            phasePhysicalOld_.reset(new volScalarField(IOobject("ibPhysicalAlphaOld",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE,false),alpha1_.oldTime()));
            rhoPhysicalOld_.reset(new volScalarField(IOobject("ibPhysicalRhoOld",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE,false),rho_.oldTime()));
            velocityPhysicalOld_.reset(new volVectorField(IOobject("ibPhysicalUOld",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE,false),U().oldTime()));
        }
    }
    else
    {
        if(runTime.controlDict().lookupOrDefault<Switch>("ibConservativeMaskRemap", true))
        {
            alpha1_.oldTime()==phasePhysicalOld_();
            rho_.oldTime()==rhoPhysicalOld_();
            U().oldTime()==velocityPhysicalOld_();
        }
        U() = U().oldTime();
        phi() = phi().oldTime();
        pd_ = pd_.oldTime();
        alpha1_ = alpha1_.oldTime();
        rho_ = rho_.oldTime();

        if (kPhysicalOld_.valid() && mesh.foundObject<volScalarField>("k"))
        {
            volScalarField& kFld =
                const_cast<volScalarField&>
                (
                    mesh.lookupObject<volScalarField>("k")
                );
            if (kFld.nOldTimes() > 0)
            {
                kFld.oldTime() == kPhysicalOld_();
            }
            kFld = kPhysicalOld_();
        }

        if
        (
            omegaPhysicalOld_.valid()
         && mesh.foundObject<volScalarField>("omega")
        )
        {
            volScalarField& omegaFld =
                const_cast<volScalarField&>
                (
                    mesh.lookupObject<volScalarField>("omega")
                );
            if (omegaFld.nOldTimes() > 0)
            {
                omegaFld.oldTime() == omegaPhysicalOld_();
            }
            omegaFld = omegaPhysicalOld_();
        }

        if (nutPhysicalOld_.valid() && mesh.foundObject<volScalarField>("nut"))
        {
            volScalarField& nutFld =
                const_cast<volScalarField&>
                (
                    mesh.lookupObject<volScalarField>("nut")
                );
            if (nutFld.nOldTimes() > 0)
            {
                nutFld.oldTime() == nutPhysicalOld_();
            }
            nutFld = nutPhysicalOld_();
        }
    }

    // Take a reference to the pimple control
   // pimpleControl& pimple = fluidModel::pimple();
   pimpleControl pimple(mesh);
//correctPhi(pimple,pdRefCell_,pdRefValue);
    // For now, we check for FSI mesh update here; a better way will be to
    // create a FSI dynamicFvMesh: to-do
    fvc::makeAbsolute(phi(), U());
    // Remap IB wall-function caches across the immersed-boundary update.
    static const bool wfRemap = !(std::getenv("IB_WF_REMAP") && std::string(std::getenv("IB_WF_REMAP")) == "0");
    ibTurbulence::IbWfSnapshot wfSnap; label wfPatch = -1;
    if (wfRemap) ibTurbulence::ibWfTake(mesh, U(), wfSnap, wfPatch);
    bool meshChanged = mesh.update();//false;
    if (wfRemap && meshChanged) ibTurbulence::ibWfRestore(mesh, U(), wfSnap, wfPatch);
     reduce(meshChanged, orOp<bool>());

   
//#   include "volContinuity.H"
   

    // Update gh fields as the mesh may have moved
    /*gh_ = g() & mesh.C();
    ghf_ = g() & mesh.Cf();*/
    
#   include "createIbMasks.H"
fvc::makeRelative(phi(), U());	
    if(runTime.controlDict().lookupOrDefault<Switch>("ibConservativeMaskRemap", true))
    {
        const scalarField beforeRemap(alpha1_.internalField());
        ibMaskRemap(alpha1_,U(),rho_,phaseMaskStepStart_,cellIbMaskExt,pd_,rho1_,rho2_);
    }
    if(runTime.controlDict().lookupOrDefault<Switch>("ibFreshCellPressureSeed", true))
    {
        ibSeedFreshPressure(pd_,phaseMaskStepStart_,cellIbMaskExt);
    }
    // Moving-wall IB turbulence: k/omega/nut in newly live cells anchored to t^{n-1}
    {
        boolList ibTurbPrevLive(mesh.nCells(), true);
        if (phaseMaskStepStart_.size() == mesh.nCells())
        {
            forAll(phaseMaskStepStart_, cellI)
            {
                ibTurbPrevLive[cellI] = (phaseMaskStepStart_[cellI] > 0.5);
            }
        }
        bool anyChanged = meshChanged;
        ibTurbulence::ibFreshTurb(mesh, ibTurbPrevLive, anyChanged);
    }


    //if (correctPhi && meshChanged)
    if (meshChanged)
    {
        //correctPhi(pimple, pdRefCell_, pdRefValue_);
        fluidModel::continuityErrs();

	    // Note: we should store pcorrTypes
	    wordList pcorrTypes
	    (
		pd_.boundaryField().size(),
		zeroGradientFvPatchScalarField::typeName
	    );

	    for (label i = 0; i < pd_.boundaryField().size(); i++)
	    {
		if (pd_.boundaryField()[i].fixesValue())
		{
		    pcorrTypes[i] = fixedValueFvPatchScalarField::typeName;
		}
	    }

	    volScalarField pcorr
	    (
		IOobject
		(
		    "pcorr",
		    runTime.timeName(),
		    mesh,
		    IOobject::NO_READ,
		    IOobject::NO_WRITE
		),
		mesh,
		dimensionedScalar("pcorr", pd_.dimensions(), 0.0),
		pcorrTypes
	    );

	    dimensionedScalar rAUf
	    (
		"(1|A(U))",
		dimTime/rho_.dimensions(),
		runTime.deltaT().value()
	    );

	    phi() = (fvc::interpolate(U()) & mesh.Sf());
	    immersedBoundaryAdjustPhi(phi(), U());
	    adjustPhi(phi(), U(), pcorr);

	#ifdef OPENFOAMESIORFOUNDATION
	    mesh.setFluxRequired(pcorr.name());
	#else
	    mesh.schemesDict().setFluxRequired(pcorr.name());
	#endif

	    while (pimple.correctNonOrthogonal())
	    {
		fvScalarMatrix pcorrEqn
		(
		    fvm::laplacian(rAUf, pcorr) == fvc::div(phi())
		);

		pcorrEqn.setReference(pdRefCell_, pdRefValue_); 
		// Speed variant: warm-start from the previous pcorr solution (same
		// tolerance, so the converged flux is unchanged within tolerance).
		static scalarField ibPcorrGuess;
		if(ibPcorrGuess.size()==pcorr.internalField().size())pcorr.internalField()=ibPcorrGuess;
		pcorrEqn.solve();
		ibPcorrGuess=pcorr.internalField();

		if (pimple.finalNonOrthogonalIter())
		{
		    phi() -= pcorrEqn.flux();

		    if
		    (
			debug::optimisationSwitchFromDict
			(
			    "immersedBoundaryEnforceWallFlux",
			    1
			)
		    )
		    {
			immersedBoundaryAdjustPhi(phi(), U());
		    }
		}
	    }
//#           include "immersedBoundaryContinuityErrs.H"
	    //fluidModel::continuityErrs();

	    // Courant number
	    //fluidModel::CourantNo();

	    // Recalculate rhoPhi from rho
	    //rhoPhi_ = fvc::interpolate(rho_)*phi();
    }

    // Make the fluxes relative to the mesh motion 
    //fvc::makeRelative(phi(), U());

    while (pimple.loop())
    {
#ifdef OPENFOAMESIORFOUNDATION
        mixture_.correct();
#else
        twoPhaseProperties_.correct();
#endif
        solveAlphaEqnSubCycle(pimple,faceIbMask,cellIbMask);
        fvVectorMatrix UEqn(solveUEqn(pimple));
        
        // --- PISO loop
        while (pimple.correct())
        {
            //solvePEqn(pimple, UEqn, pdRefCell_, pdRefValue_);
	    volScalarField rUA(1.0/UEqn.A());
	    surfaceScalarField rUAf(fvc::interpolate(rUA));

	    U() = rUA*UEqn.H();
	    
	    U().correctBoundaryConditions();
#   include "limitU.H"
		surfaceScalarField transientFluxCorrection
		(
		    "transientFluxCorrection",
		    fvc::ddtPhiCorr(rUA, rho_, U(), phi())
		);

		Info<< "transient flux correction: max="
		    << max(mag(transientFluxCorrection)).value()
		    << endl;

		surfaceScalarField phiU
		(
		    "phiU",
		    faceIbMask
		   *(
		        (fvc::interpolate(U()) & mesh.Sf())
		      + transientFluxCorrection
		    )
		);


		    // Match interFoam: balance the velocity-predicted boundary flux
		    // before adding surface-tension and hydrostatic fluxes.  Applying
		    // adjustPhi to the completed flux injects a large correction into the
		    // light phase at the wave inlet/free-surface intersection.
		    adjustPhi(phiU, U(), pd_);

	    phi() = phiU +
		 faceIbMask*(
	#ifdef OPENFOAMESIORFOUNDATION
		fvc::interpolate(mixture_.sigmaK())*fvc::snGrad(alpha1_)
	#else
		fvc::interpolate(interface_.sigmaK())*fvc::snGrad(alpha1_)
	#endif
	      - ghf_*fvc::snGrad(rho_)
	    )*rUAf*mesh.magSf();
	    

		   immersedBoundaryAdjustPhi(phi(), U());
	    while (pimple.correctNonOrthogonal())
	    {
		fvScalarMatrix pdEqn
		(
		    fvm::laplacian(rUAf, pd_, "laplacian(rAU,pd)") == fvc::div(phi())
		);

		pdEqn.setReference(pdRefCell_, pdRefValue_);

		// Divergence guard: BiCGStab occasionally returns a solution whose
		// residual grew (e.g. 0.003 -> 36), which drives a 1e4 m/s velocity
		// and a 1e5 N plate load.  Keep the pre-solve pressure in that case;
		// pdEqn.flux() then uses the previous corrector's pressure.
		const scalarField pdBeforeSolve(pd_.internalField());

		const lduSolverPerformance pdPerf = pdEqn.solve
		(
	#ifdef OPENFOAMESIORFOUNDATION
		    mesh.solver(pd_.select(pimple.finalInnerIter()))
	#else
		    mesh.solutionDict().solver(pd_.select(pimple.finalInnerIter()))
	#endif
		);

		if
		(
		    !(pdPerf.finalResidual() <= pdPerf.initialResidual())
		)
		{
		    pd_.internalField() = pdBeforeSolve;
		    pd_.correctBoundaryConditions();
		    Info<< "PD_DIVERGENCE_GUARD: rejected pd solve, initial="
		        << pdPerf.initialResidual() << " final="
		        << pdPerf.finalResidual() << " iters="
		        << pdPerf.nIterations()
		        << "; restored pre-solve pressure" << endl;
		}

		if (pimple.finalNonOrthogonalIter())
		{
		    phi() -= pdEqn.flux();

		    if
		    (
			debug::optimisationSwitchFromDict
			(
			    "immersedBoundaryEnforceWallFlux",
			    1
			)
		    )
		    {
			immersedBoundaryAdjustPhi(phi(), U());
		    }
		}
	    }

	    // Match the reference interIbFoam pressure equation.  fvSolution
	    // supplies a pd field-relaxation factor, but it has no effect unless
	    // relax() is called explicitly before reconstructing the velocity.
	    pd_.relax();
	 
		    tmp<volVectorField> tVelocityCorrection =
		        rUA*fvc::reconstruct((phi() - phiU)/rUAf);
		    const volVectorField& velocityCorrection =
		        tVelocityCorrection();

		    if (!Pstream::parRun())
		    {
		        const volScalarField magVelocityCorrection
		        (
		            mag(velocityCorrection)
		        );
		        const label maxCorrectionCell =
		            findMax(magVelocityCorrection.internalField());

		        Info<< "pressure velocity correction: max="
		            << magVelocityCorrection[maxCorrectionCell]
		            << " cell=" << maxCorrectionCell
		            << " C=" << mesh.C()[maxCorrectionCell]
		            << " Ubefore=" << U()[maxCorrectionCell]
		            << " correction=" << velocityCorrection[maxCorrectionCell]
		            << " pd=" << pd_[maxCorrectionCell]
		            << " rUA=" << rUA[maxCorrectionCell]
		            << " rho=" << rho_[maxCorrectionCell]
		            << " alpha=" << alpha1_[maxCorrectionCell]
		            << endl;
		    }

		    U() += velocityCorrection;
	    U().correctBoundaryConditions();

	    //fluidModel::continuityErrs();

	    // Make the fluxes relative to the mesh motion
	    //fvc::makeRelative(phi(), U());
        }
#   include "limitU.H"

        pd_.correctBoundaryConditions();
        p() = pd_ + cellIbMaskExt*rho_*gh_;
        p().correctBoundaryConditions();


        turbulence_().correct();

    }

    // Make the fluxes absolute for when runTime++ is called
    //fvc::makeAbsolute(phi(), U());

    phaseMaskLatest_=cellIbMaskExt.internalField();

    // The mask fields are local to evolve(), so AUTO_WRITE cannot write them
    // after this function returns.  Write the cell mask here when requested.
    if
    (
        runTime.outputTime()
     && runTime.controlDict().lookupOrDefault<Switch>
        (
            "writeIbCellMask",
            false
        )
    )
    {
        cellIbMask.write();
        cellIbMaskExt.write();
    }
#else
    notImplemented("Not yet implemented for this version of OpenFOAM/FOAM");
#endif

    return 0;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluidModels
} // End namespace Foam

#endif

// ************************************************************************* //
