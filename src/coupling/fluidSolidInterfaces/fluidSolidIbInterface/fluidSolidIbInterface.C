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
#include "fluidSolidIbInterface.H"
#include "volFields.H"
#include "polyPatchID.H"
#include "primitivePatchInterpolation.H"
#include "twoDPointCorrector.H"
#include "immersedBoundaryPolyPatch.H"
#include "immersedBoundaryFvPatch.H"
#include "triSurfaceMesh.H"
#include "immersedBoundaryFvPatchFields.H"
#ifndef OPENFOAMESIORFOUNDATION
    #include "tetPointFields.H"
    #include "fixedValueTetPolyPatchFields.H"
    #include "tetPolyPatchInterpolation.H"
    #include "tetFemMatrices.H"
    #include "newSubsetMotionSolverFvMesh.H"
    #include "newSubsetMotionSolverFvMesh.H"
    #include "FieldSumOp.H"
#endif
#include "fixedValuePointPatchFields.H"
#include "ZoneIDs.H"
#include "elasticWallPressureFvPatchScalarField.H"
#include "movingWallPressureFvPatchScalarField.H"
#include "RBFMeshMotionSolver.H"
#include "FieldSumOp.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(fluidSolidIbInterface, 0);
    defineRunTimeSelectionTable(fluidSolidIbInterface, dictionary);
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


namespace
{
    // Zero the components that a two-dimensional coupling does not carry.
    void applyComponentMask(Foam::vectorField& f, const Foam::vector& mask)
    {
        forAll(f, i)
        {
            f[i] = Foam::cmptMultiply(f[i], mask);
        }
    }
}

Foam::vector Foam::fluidSolidIbInterface::couplingTractionMask() const
{
    return fsiProperties_.lookupOrDefault<vector>
    (
        "couplingTractionMask", vector(1, 1, 1)
    );
}


Foam::vector Foam::fluidSolidIbInterface::couplingDisplacementMask() const
{
    return fsiProperties_.lookupOrDefault<vector>
    (
        "couplingDisplacementMask", vector(1, 1, 1)
    );
}

bool Foam::fluidSolidIbInterface::updateCoupled()
{
    if (couplingStartTime_ > SMALL && !coupled_)
    {
        if (runTime().value() > (couplingStartTime_ - SMALL))
        {
            InfoIn("fluidSolidIbInterface::updateCoupled()")
                << "Enabling fluid-solid coupling" << endl;

            // Enable coupling
            coupled_ = true;

            return true;
        }
    }

    return false;
}


void Foam::fluidSolidIbInterface::calcInterfaceToInterfaceList() const
{
    if (interfaceToInterfaceList_.size())
    {
        FatalErrorIn
        (
            "void Foam::fluidSolidIbInterface::"
            "calcInterfaceToInterfaceList() const"
        )   << "List already set!" << abort(FatalError);
    }

    interfaceToInterfaceList_.setSize(nGlobalPatches_);

    // To maintain backwards compatibility, we will add a default dict
    {
        dictionary emptyDict;
        fsiProperties_.add("GGICoeffs", emptyDict);
        fsiProperties_.add("AMICoeffs", emptyDict);
        fsiProperties_.add("RBFCoeffs", emptyDict);
        fsiProperties_.add("directMapCoeffs", emptyDict);
    }

    // Create each interface-to-interface object
    // Note: the interpolation/mapping for each interface pair can be different
    for (label interfaceI = 0; interfaceI < nGlobalPatches_; interfaceI++)
    {
        const standAlonePatch& fluidZone = globalploypatch(interfaceI);
        // Lookup the type
        const word type = fsiProperties_.lookupOrDefault<word>
        (
            "interfaceTransferMethod", "directMap"
        );

        if (type != "directMap")
        {
            interfaceToInterfaceList_.set
            (
                interfaceI,
                interfaceToInterfaceIbMapping::New
                (
                    type,
                    fsiProperties_.subDict(type + "Coeffs"),
                    fluidMesh().boundaryMesh()[fluidPatchIndices()[interfaceI]],
                    solidMesh().boundaryMesh()[solidPatchIndices()[interfaceI]],
                    fluidZone,
                    solid().globalPatches()[interfaceI]
                )
            );
        }
    }
}


void Foam::fluidSolidIbInterface::
calcAccumulatedFluidInterfacesDisplacements() const
{
    if (accumulatedFluidInterfacesDisplacementsList_.size())
    {
        FatalErrorIn
        (
            "void fluidSolidIbInterface::"
            "calcAccumulatedFluidInterfacesDisplacements() const"
        )   << "List already exists!" << abort(FatalError);
    }

    accumulatedFluidInterfacesDisplacementsList_.setSize
    (
        nGlobalPatches_
    );

    forAll(fluid().globalPatches(), interfaceI)
    {
        const label patchID =
            fluid().globalPatches()[interfaceI].patch().index();

        const word accumulatedFluidInterfaceDisplacementName
        (
            "accumulatedFluidInterfaceDisplacement" + Foam::name(interfaceI)
        );

        // Accumulated fluid interface displacement
        IOobject accumulatedFluidInterfaceDisplacementHeader
        (
            accumulatedFluidInterfaceDisplacementName,
            fluid().runTime().timeName(),
            fluidMesh(),
            IOobject::MUST_READ
        );

        if
        (
#ifdef OPENFOAMESIORFOUNDATION
            accumulatedFluidInterfaceDisplacementHeader.typeHeaderOk
            <
            vectorIOField
            >
            (
                true
            )
#else
            accumulatedFluidInterfaceDisplacementHeader.headerOk()
#endif
        )
        {
            Pout<< "Reading accumulated fluid interface "
                << "displacement for global patch "
                << fluidMesh().boundary()[patchID].name()
                << " from disk" << endl;

            accumulatedFluidInterfacesDisplacementsList_.set
            (
                interfaceI,
                new vectorIOField
                (
                    IOobject
                    (
                        accumulatedFluidInterfaceDisplacementName,
                        fluid().runTime().timeName(),
                        fluidMesh(),
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    )
                )
            );
        }
        else
        {
            accumulatedFluidInterfacesDisplacementsList_.set
            (
                interfaceI,
                new vectorIOField
                (
                    IOobject
                    (
                        accumulatedFluidInterfaceDisplacementName,
                        fluid().runTime().timeName(),
                        fluidMesh(),
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    vectorField
                    (
                        fluidMesh().boundaryMesh()
                        [
                            fluidPatchIndices()[interfaceI]
                        ].nPoints(),
                        vector::zero
                    )
                )
            );
        }
    }
}


Foam::PtrList<Foam::vectorIOField>&
Foam::fluidSolidIbInterface::accumulatedFluidInterfacesDisplacements()
{
    if (accumulatedFluidInterfacesDisplacementsList_.empty())
    {
        calcAccumulatedFluidInterfacesDisplacements();
    }

    return accumulatedFluidInterfacesDisplacementsList_;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fluidSolidIbInterface::fluidSolidIbInterface
(
    const word& type,
    Time& runTime,
    const word& region
)
:
    physicsModel(type, runTime),
    IOdictionary
    (
        IOobject
        (
            "fsiProperties",
            runTime.constant(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    fsiProperties_(subDict(type + "Coeffs")),
    fluid_(fluidModel::New(runTime, "fluid")),
    solid_(solidModel::New(runTime, "solid")),
    solidPatchNames_(),
    fluidPatchNames_(),
    solidPatchIndices_(),
    globalpp_(NULL),
    faceToGlobalAddrPtr_(NULL),
    pointToGlobalAddrPtr_(NULL),
    transportProperties_
    (
        IOobject
        (
            "transportProperties",
            runTime.constant(),
            fluidMesh(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    nu_(transportProperties_.lookup("nu")),
    rho_(transportProperties_.lookup("rho")),
    fluidPatchIndices_(),
    nGlobalPatches_(-1),
    interfaceToInterfaceList_(),
    interfaceToInterfacelist(),
    outerCorrTolerance_
    (
        fsiProperties_.lookupOrDefault<scalar>("outerCorrTolerance", 1e-06)
    ),
    forceCorrTolerance_
    (
        fsiProperties_.lookupOrDefault<scalar>
        (
            "forceCorrTolerance", -1.0
        )
    ),
    nOuterCorr_
    (
        fsiProperties_.lookupOrDefault<int>("nOuterCorr", 30)
    ),
    additionalMeshCorrection_
    (
        fsiProperties_.lookupOrDefault<Switch>
        (
            "additionalMeshCorrection", false
        )
    ),
    coupled_
    (
        fsiProperties_.lookupOrDefault<Switch>("coupled", true)
    ),
    couplingStartTime_
    (
        fsiProperties_.lookupOrDefault<scalar>("couplingStartTime", -1.0)
    ),
    predictor_(fsiProperties_.lookupOrDefault<Switch>("predictor", false)),
    interfaceDeformationLimit_
    (
        fsiProperties_.lookupOrDefault<scalar>("interfaceDeformationLimit", 0.0)
    ),
    fluidZonesPointsDispls_(),
    fluidZonesPointsDisplsRef_(),
    fluidZonesPointsDisplsPrev_(),
    solidZonesPointsDispls_(),
    ftrpointsdispls_(),
    fluidPoints_(),
    solidPoints_(),
    referenceTriFaces_(),
    referenceIbPointAddressing_(),
    referenceIbSolidPointAddressing_(),
    referenceIbSolidPointMultiplicity_(),
    referenceIbPoints_(),
    solidZonesPointsDisplsRef_(),
    interfacesPointsDispls_(),
    interfacesPointsDisplsPrev_(),
    residuals_(),
    residualsPrev_(),
    maxResidualsNorm_(),
    maxIntsDisplsNorm_(),
    solidZoneTractions_(),
    forceResidualNorm_(GREAT),
    outerCorr_(0),
    writeResidualsToFile_
    (
        fsiProperties_.lookupOrDefault<Switch>("writeResidualsToFile", false)
    ),
    residualFilePtr_(),
    interpolatorUpdateFrequency_
    (
        fsiProperties_.lookupOrDefault<int>("interpolatorUpdateFrequency", 0)
    ),
    accumulatedFluidInterfacesDisplacementsList_()
    
{
    Info<< "additionalMeshCorrection: " << additionalMeshCorrection_ << endl;

    // Check if couplingStartTime is specified
    if (couplingStartTime_ > SMALL)
    {
        if (coupled_)
        {
            WarningIn(type + "::fsiProperties(...)")
                << "When using the coupilngStartTime option, the coupled "
                << "option should be set to off: resetting coupled to off"
                << endl;

            coupled_ = false;
        }
    }
	
 
    // Read interface patches names for regions
    // To maintain backwards compatibility, we will first check if a single
    // interface pair are defined, then we will check for multiple interface
    // pairs

    if
    (
        fsiProperties_.found("solidPatch")
     && fsiProperties_.found("fluidPatch")
     && !fsiProperties_.found("solidPatches")
     && !fsiProperties_.found("fluidPatches")
    )
    {
        solidPatchNames_.setSize(1, word(fsiProperties_.lookup("solidPatch")));
        fluidPatchNames_.setSize(1, word(fsiProperties_.lookup("fluidPatch")));
    }
    else if
    (
        !fsiProperties_.found("solidPatch")
     && !fsiProperties_.found("fluidPatch")
     && fsiProperties_.found("solidPatches")
     && fsiProperties_.found("fluidPatches")
    )
    {
        solidPatchNames_ = wordList(fsiProperties_.lookup("solidPatches"));
        fluidPatchNames_ = wordList(fsiProperties_.lookup("fluidPatches"));

        if (solidPatchNames_.size() != fluidPatchNames_.size())
        {
            FatalErrorIn("fluidSolidIbInterface::fluidSolidIbInterface(...)")
                << "Defined number of coupled fluid and solid patches "
                << "must be equal!" << nl
                << "Currently, there are " << solidPatchNames_.size()
                << " solid interface patches and " << fluidPatchNames_.size()
                << " patches!" << abort(FatalError);
        }
    }
    else
    {
        FatalErrorIn("fluidSolidIbInterface::fluidSolidIbInterface(...)")
            << "Either 'solidPatch' and 'fluidPatch' should be defined OR "
            << "'solidPatches' and 'fluidPatches' but not both or neither!"
            << abort(FatalError);
    }
    
    solidPatchIndices_.setSize(solidPatchNames_.size(), label(-1));
    fluidPatchIndices_.setSize(fluidPatchNames_.size(), label(-1));

    // loop over all coupled patches
    forAll(solidPatchNames_, interfaceI)
    {
        // Solid patch index
        const polyPatchID solidPatch
        (
            solidPatchNames_[interfaceI],
            solidMesh().boundaryMesh()
        );

        if (!solidPatch.active())
        {
            FatalErrorIn("fluidSolidIbInterface::fluidSolidIbInterface(...)")
                << "Solid patch name " << solidPatchNames_[interfaceI]
                << " not found!" << abort(FatalError);
        }

        solidPatchIndices_[interfaceI] = solidPatch.index();
    }
    
    // Create solid global patches
    solid().makeGlobalPatches(solidPatchNames_);

    // loop over all coupled patches
    forAll(fluidPatchNames_, interfaceI)
    {
        // Fluid patch index
        const polyPatchID fluidPatch
        (
            fluidPatchNames_[interfaceI],
            fluidMesh().boundaryMesh()
        );

        if (!fluidPatch.active())
        {
            FatalErrorIn("fluidSolidIbInterface::fluidSolidIbInterface(...)")
                << "Fluid patch name " << fluidPatchNames_[interfaceI]
                << " not found!" << abort(FatalError);
        }

        fluidPatchIndices_[interfaceI] = fluidPatch.index();
    }
	
    // Create fluid global patches
    fluid().makeGlobalPatches(fluidPatchNames_);
    
    // Set the number of global poly patches: solid or fluid
    nGlobalPatches_ = fluid().globalPatches().size();
    
    // Set interface fields list size and initialize residual
    fluidZonesPointsDispls_.setSize(nGlobalPatches_);
    fluidZonesPointsDisplsRef_.setSize(nGlobalPatches_);
    fluidZonesPointsDisplsPrev_.setSize(nGlobalPatches_);
    solidZonesPointsDispls_.setSize(nGlobalPatches_);
    ftrpointsdispls_.setSize(nGlobalPatches_);
    fluidPoints_.setSize(nGlobalPatches_);
    solidPoints_.setSize(nGlobalPatches_);
    referenceTriFaces_.setSize(nGlobalPatches_);
    referenceIbPointAddressing_.setSize(nGlobalPatches_);
    referenceIbSolidPointAddressing_.setSize(nGlobalPatches_);
    referenceIbSolidPointMultiplicity_.setSize(nGlobalPatches_);
    referenceIbPoints_.setSize(nGlobalPatches_);
    solidZonesPointsDisplsRef_.setSize(nGlobalPatches_);
    interfacesPointsDispls_.setSize(nGlobalPatches_);
    interfacesPointsDisplsPrev_.setSize(nGlobalPatches_);
    residuals_.setSize(nGlobalPatches_);
    residualsPrev_.setSize(nGlobalPatches_);
    maxResidualsNorm_.setSize(nGlobalPatches_);
    maxIntsDisplsNorm_.setSize(nGlobalPatches_);
    solidZoneTractions_.setSize(nGlobalPatches_);

    initializeFields();
    
	
    /*forAll(residuals_, interfaceI)
    {	
        const standAlonePatch& fluidZone = globalploypatch(interfaceI);
        triSurfaceMesh ftrIbSurface_
	    (
		IOobject
		(
		    fluidPatchNames_[interfaceI]  + ".ftr",
		    fluidMesh().time().constant(),//fluid().mesh().time().constant(),      // instance
		    "triSurface",                // local
		    fluidMesh(),//mesh,                        // registry
		    IOobject::MUST_READ,
		    IOobject::AUTO_WRITE
		)
	    );
        residuals_[interfaceI] = vectorField
        (
            ftrIbSurface_.nPoints(),
            //fluidZone.nPoints(),
            vector::zero
        );
    }*/
interfaceToInterfaceList();
    forAll(fluidPoints_, interfaceI)
    {	
        const standAlonePatch& fluidZone = globalploypatch(interfaceI);         
        fluidPoints_[interfaceI] = vectorField
        (
            fluidZone.nPoints(),
            vector::zero
        );
        forAll(fluidPoints_[interfaceI],i)
        {
        	 vector k= fluidZone.points()[i];
        	 fluidPoints_[interfaceI][i] = k;
        }
    }
	
	forAll(solidPoints_, interfaceI)
	{	
	    const standAlonePatch& solidZone =
	        solid().globalPatches()[interfaceI].globalPatch();
        solidPoints_[interfaceI] = vectorField
        (
            solidZone.nPoints(),
            vector::zero
        );
        forAll(solidPoints_[interfaceI],i)
	    {
	    	solidPoints_[interfaceI][i] = solidZone.points()[i];
	    }
	}

    // The immersed tri-surface is read from the constant reference geometry.
    // On restart the solid mesh and pointD are already at the saved position,
    // so restore the IB geometry before the first force transfer.  Keep
    // fluidPoints_ and solidPoints_ as reference coordinates: the direct
    // displacement/traction maps below intentionally use this fixed topology.
    if (fluidMesh().time().value() > SMALL)
    {
        const pointIOField constantSolidPoints
        (
            IOobject
            (
                "points",
                solidMesh().time().constant(),
                polyMesh::meshSubDir,
                solidMesh(),
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        forAll(solidPoints_, interfaceI)
        {
            const pointField patchConstantPoints
            (
                constantSolidPoints,
                solid().globalPatches()[interfaceI].patch().meshPoints()
            );

            solidPoints_[interfaceI] =
                solid().globalPatches()[interfaceI].patchPointToGlobal
                (
                    patchConstantPoints
                );

            // The former interface-only nearest-point restart check is not
            // valid for this closed FTR surface: points on the rear face are
            // one half-thickness away from the named interface patch.  The
            // complete solid-point addressing below covers all 190 FTR points
            // (including thickness and base points) and is the authoritative
            // restart map.

            // Previous interface-only restart mapping retained for auditability.
#if 0
            vectorField fluidZoneTotalDispl
            (
                fluidPoints_[interfaceI].size(),
                vector::zero
            );
            const labelList& ibPointAddressing =
                referenceIbPointAddressing_[interfaceI];
            polyPatchID patchID
            (
                fluidPatchNames_[interfaceI],
                fluidMesh().boundaryMesh()
            );
            const immersedBoundaryPolyPatch& cibPatch =
                refCast<const immersedBoundaryPolyPatch>
                (
                    fluidMesh().boundaryMesh()[patchID.index()]
                );
            immersedBoundaryPolyPatch& ibPatch =
                const_cast<immersedBoundaryPolyPatch&>(cibPatch);
            pointField restartIbPoints(ibPatch.ibMesh().points());

            if (ibPointAddressing.size() != restartIbPoints.size())
            {
                FatalErrorIn
                (
                    "fluidSolidIbInterface::fluidSolidIbInterface(...)"
                )
                    << "IBM restart addressing/point count mismatch on "
                    << "interface " << interfaceI << ": addressing="
                    << ibPointAddressing.size() << ", points="
                    << restartIbPoints.size() << abort(FatalError);
            }

            forAll(restartIbPoints, ibPointI)
            {
                restartIbPoints[ibPointI] +=
                    fluidZoneTotalDispl[ibPointAddressing[ibPointI]];
            }
#endif

            const word transferMethod = fsiProperties_.lookupOrDefault<word>
            (
                "interfaceTransferMethod", "directMap"
            );
            const labelList& ibSolidPointAddressing =
                referenceIbSolidPointAddressing_[interfaceI];
            const scalarField& ibSolidPointMultiplicity =
                referenceIbSolidPointMultiplicity_[interfaceI];
            vectorField fullSurfacePointD
            (
                ibSolidPointAddressing.size(),
                vector::zero
            );

            if (transferMethod == "directMap")
            {
                const vectorField& localSolidPointD =
                    solid().pointD().internalField();

                forAll(ibSolidPointAddressing, ibPointI)
                {
                    const label solidPointI =
                        ibSolidPointAddressing[ibPointI];

                    if (solidPointI >= 0)
                    {
                        fullSurfacePointD[ibPointI] =
                            localSolidPointD[solidPointI];
                    }
                }

                reduce(fullSurfacePointD, FieldSumOp<vector>());

                forAll(fullSurfacePointD, ibPointI)
                {
                    fullSurfacePointD[ibPointI] /=
                        ibSolidPointMultiplicity[ibPointI];
                }
            }
            else
            {
                const standAlonePatch& fluidZone = globalploypatch(interfaceI);
                standAlonePatch solidZone =
                    solid().globalPatches()[interfaceI].globalPatch();
                pointField& solidZonePoints =
                    const_cast<pointField&>(solidZone.points());
                forAll(solidPoints_[interfaceI], ptI)
                {
                    solidZonePoints[ptI] = solidPoints_[interfaceI][ptI];
                }

                const vectorField patchPointTotalDispl
                (
                    solid().pointD().internalField(),
                    solid().globalPatches()[interfaceI].patch().meshPoints()
                );
                const vectorField solidZoneTotalDispl
                (
                    solid().globalPatches()[interfaceI].patchPointToGlobal
                    (
                        patchPointTotalDispl
                    )
                );
                vectorField fluidZoneTotalDispl
                (
                    fluidZone.points().size(),
                    vector::zero
                );
                interfaceToInterfaceList()[interfaceI].transferPointsZoneToZone
                (
                    solidZone,
                    fluidZone,
                    solidZoneTotalDispl,
                    fluidZoneTotalDispl
                );

                const labelList& ibPointAddressing =
                    referenceIbPointAddressing_[interfaceI];
                forAll(ibPointAddressing, ibPointI)
                {
                    fullSurfacePointD[ibPointI] =
                        fluidZoneTotalDispl[ibPointAddressing[ibPointI]];
                }
            }

            // Retain configured kinematic components (full 3-D by default).
            applyComponentMask(fullSurfacePointD, couplingDisplacementMask());

            polyPatchID patchID
            (
                fluidPatchNames_[interfaceI],
                fluidMesh().boundaryMesh()
            );
            const immersedBoundaryPolyPatch& cibPatch =
                refCast<const immersedBoundaryPolyPatch>
                (
                    fluidMesh().boundaryMesh()[patchID.index()]
                );
            immersedBoundaryPolyPatch& ibPatch =
                const_cast<immersedBoundaryPolyPatch&>(cibPatch);
            pointField restartIbPoints(ibPatch.ibMesh().points());

            if (fullSurfacePointD.size() != restartIbPoints.size())
            {
                FatalErrorIn
                (
                    "fluidSolidIbInterface::fluidSolidIbInterface(...)"
                )
                    << "IBM restart solid-point mapping/count mismatch on "
                    << "interface " << interfaceI << ": displacement="
                    << fullSurfacePointD.size() << ", points="
                    << restartIbPoints.size() << abort(FatalError);
            }

            restartIbPoints += fullSurfacePointD;

            ibPatch.moveTriSurfacePoints(restartIbPoints);
            ibPatch.moveTriSurfacePoints(restartIbPoints);
            const_cast<dynamicFvMesh&>(fluidMesh()).update();

            for (const char* fldName : {"alpha1", "U", "pd", "p"})
            {
                IOobject diskIo
                (
                    fldName,
                    fluidMesh().time().timeName(),
                    fluidMesh(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::NO_WRITE,
                    false
                );

                if (fluidMesh().foundObject<volScalarField>(fldName))
                {
                    volScalarField& fld =
                        const_cast<volScalarField&>
                        (
                            fluidMesh().lookupObject<volScalarField>(fldName)
                        );
                    if (diskIo.headerOk())
                    {
                        volScalarField diskFld(diskIo, fluidMesh());
                        fld.internalField() = diskFld.internalField();
                    }
                    fld.correctBoundaryConditions();
                    if (fld.nOldTimes() > 0)
                    {
                        IOobject oldIo
                        (
                            word(fldName) + "_0",
                            fluidMesh().time().timeName(),
                            fluidMesh(),
                            IOobject::READ_IF_PRESENT,
                            IOobject::NO_WRITE,
                            false
                        );
                        if (oldIo.headerOk())
                        {
                            volScalarField diskOld(oldIo, fluidMesh());
                            fld.oldTime().internalField() =
                                diskOld.internalField();
                        }
                        else
                        {
                            fld.oldTime().internalField() = fld.internalField();
                        }
                        fld.oldTime().correctBoundaryConditions();
                    }
                }
                else if (fluidMesh().foundObject<volVectorField>(fldName))
                {
                    volVectorField& fld =
                        const_cast<volVectorField&>
                        (
                            fluidMesh().lookupObject<volVectorField>(fldName)
                        );
                    if (diskIo.headerOk())
                    {
                        volVectorField diskFld(diskIo, fluidMesh());
                        fld.internalField() = diskFld.internalField();
                    }
                    fld.correctBoundaryConditions();
                    if (fld.nOldTimes() > 0)
                    {
                        IOobject oldIo
                        (
                            word(fldName) + "_0",
                            fluidMesh().time().timeName(),
                            fluidMesh(),
                            IOobject::READ_IF_PRESENT,
                            IOobject::NO_WRITE,
                            false
                        );
                        if (oldIo.headerOk())
                        {
                            volVectorField diskOld(oldIo, fluidMesh());
                            fld.oldTime().internalField() =
                                diskOld.internalField();
                        }
                        else
                        {
                            fld.oldTime().internalField() = fld.internalField();
                        }
                        fld.oldTime().correctBoundaryConditions();
                    }
                }
            }

            if
            (
                fluidMesh().foundObject<volScalarField>("rho")
             && fluidMesh().foundObject<volScalarField>("alpha1")
             && fluidMesh().foundObject<IOdictionary>("transportProperties")
            )
            {
                const IOdictionary& tp =
                    fluidMesh().lookupObject<IOdictionary>
                    (
                        "transportProperties"
                    );
                if (tp.found("phase1") && tp.found("phase2"))
                {
                    const dimensionedScalar rho1
                    (
                        tp.subDict("phase1").lookup("rho")
                    );
                    const dimensionedScalar rho2
                    (
                        tp.subDict("phase2").lookup("rho")
                    );
                    const volScalarField& alpha1 =
                        fluidMesh().lookupObject<volScalarField>("alpha1");
                    volScalarField& rho =
                        const_cast<volScalarField&>
                        (
                            fluidMesh().lookupObject<volScalarField>("rho")
                        );
                    rho.internalField() =
                        alpha1.internalField()*rho1.value()
                      + (scalar(1) - alpha1.internalField())*rho2.value();
                    rho.correctBoundaryConditions();
                    if (rho.nOldTimes() > 0)
                    {
                        rho.oldTime().internalField() = rho.internalField();
                        rho.oldTime().correctBoundaryConditions();
                    }
                }
            }

            Info<< "Restored immersed interface " << interfaceI
                << " to saved solid displacement at time "
                << fluidMesh().time().timeName() << endl;
        }
    }
    // Check if deprecated option rbfInterpolation is specified
    if (fsiProperties_.found("rbfInterpolation"))
    {
        FatalErrorIn("fluidSolidIbInterface::fluidSolidIbInterface(...)")
            << "The 'rbfInterpolation' is deprecated: instead please use the "
            << "'transferMethod' to specify the approach" << abort(FatalError);
    }

    // Force creation of interface-to-interface objects as they may need to read
    // fields on restart
    //interfaceToInterfaceList();
    
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fluidSolidIbInterface::~fluidSolidIbInterface()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::autoPtr<Foam::fluidSolidIbInterface> Foam::fluidSolidIbInterface::New
(
    Time& runTime,
    const word& region
)
{
    word fsiTypeName;

    // Enclose the creation of the dictionary to ensure it is
    // deleted before the fluid is created otherwise the dictionary
    // is entered in the database twice
    {
        IOdictionary fsiProperties
        (
            IOobject
            (
                "fsiProperties",
                runTime.constant(),
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        fsiProperties.lookup("fluidSolidIbInterface")
            >> fsiTypeName;
    }

    Info<< "Selecting fluidSolidIbInterface " << fsiTypeName << endl;

    dictionaryConstructorTable::iterator cstrIter =
        dictionaryConstructorTablePtr_->find(fsiTypeName);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalErrorIn
        (
            "fluidSolidIbInterface::New(Time&, const word&)"
        )   << "Unknown fluidSolidIbInterface type " << fsiTypeName
            << endl << endl
            << "Valid fluidSolidIbInterface types are :" << endl
            << dictionaryConstructorTablePtr_->toc()
            << exit(FatalError);
    }

    return autoPtr<fluidSolidIbInterface>(cstrIter()(runTime, region));
}


Foam::OFstream& Foam::fluidSolidIbInterface::residualFile()
{
    if (Pstream::parRun())
    {
        if (!Pstream::master())
        {
            FatalErrorIn
            (
                "Foam::OFstream& Foam::fluidSolidIbInterface::residualFile()"
            )   << "Only the master processor can call this functon!"
                << abort(FatalError);
        }
    }

    if (residualFilePtr_.empty())
    {
        const fileName historyDir = runTime().path()/"residuals";
        mkDir(historyDir);
        residualFilePtr_.set(new OFstream(historyDir/"fsiResiduals.dat"));
        residualFilePtr_()
            << "Time outerCorrector residual" << endl;
    }

    return residualFilePtr_();
}


const Foam::PtrList<Foam::interfaceToInterfaceIbMapping>&
Foam::fluidSolidIbInterface::interfaceToInterfaceList() const
{
    if (!interfaceToInterfaceList_.size())
    {
        calcInterfaceToInterfaceList();
    }

    return interfaceToInterfaceList_;
}


Foam::vector Foam::fluidSolidIbInterface::totalForceOnInterface
(
    const standAlonePatch& zone, const vectorField& zoneTraction
) const
{
    const vectorField& localPoints = zone.localPoints();
    const faceList& localFaces = zone.localFaces();

    // Calculate face area vectors
    vectorField S(localFaces.size(), vector::zero);
    forAll(S, faceI)
    {
#ifdef OPENFOAMFOUNDATION
        S[faceI] = localFaces[faceI].area(localPoints);
#else
        S[faceI] = localFaces[faceI].normal(localPoints);
#endif
    }

    // No need for global sum as the zone is already global
    return sum(zoneTraction*mag(S));
}


void Foam::fluidSolidIbInterface::setDeltaT(Time& runTime)
{
    // For now, the fluid sets the time-step
    fluid().setDeltaT(runTime);
}


void Foam::fluidSolidIbInterface::initializeFields()
{
    outerCorr_ = 0;
    
    forAll(fluid().globalPatches(), interfaceI)
    {
        const standAlonePatch& fluidZone = globalploypatch(interfaceI);
        triSurfaceMesh ftrIbSurface_
	    (
		IOobject
		(
		    fluidPatchNames_[interfaceI]  + ".ftr",
		    fluidMesh().time().constant(),//fluid().mesh().time().constant(),      // instance
		    "triSurface",                // local
		    fluidMesh(),//mesh,                        // registry
		    IOobject::MUST_READ,
		    IOobject::AUTO_WRITE
		)
	    );
        
        polyPatchID patchID
        (
            fluidPatchNames_[interfaceI],
            fluidMesh().boundaryMesh()
        );
        const immersedBoundaryPolyPatch& ibPatch =
            refCast<const immersedBoundaryPolyPatch>
            (
                fluidMesh().boundaryMesh()[patchID.index()]
            );
        const pointField& currentIbPoints = ibPatch.ibMesh().points();
        const pointField& referenceIbPoints = referenceIbPoints_[interfaceI];

        if
        (
            currentIbPoints.size() != ftrIbSurface_.nPoints()
         || referenceIbPoints.size() != currentIbPoints.size()
        )
        {
            FatalErrorIn("fluidSolidIbInterface::initializeFields()")
                << "Immersed-surface point count mismatch on interface "
                << interfaceI << ": current=" << currentIbPoints.size()
                << ", reference=" << referenceIbPoints.size()
                << ", file=" << ftrIbSurface_.nPoints()
                << abort(FatalError);
        }

        // Store the absolute displacement currently represented by the
        // runtime tri-surface.  Do not reset this to zero at every physical
        // time step: doing so makes relaxed pointDD errors accumulate.
        fluidZonesPointsDispls_[interfaceI] =
            currentIbPoints - referenceIbPoints;
            

        fluidZonesPointsDisplsRef_[interfaceI] =
            fluidZonesPointsDispls_[interfaceI];

        fluidZonesPointsDisplsPrev_[interfaceI] =
            fluidZonesPointsDispls_[interfaceI];
        
        //residualsPrev_[interfaceI] = residuals_[interfaceI];
        
        residuals_[interfaceI] =
            vectorField
            (
                //fluidZone.nPoints(),
                ftrIbSurface_.nPoints(),
                vector::zero
            );
                  

        solidZonesPointsDispls_[interfaceI] =
            vectorField
            (
                fluidZone.nPoints(),
                vector::zero
            );
//Pout<< solidZonesPointsDispls_[interfaceI]<<endl;
        solidZonesPointsDisplsRef_[interfaceI] =
            vectorField
            (
                fluidZone.nPoints(),
                vector::zero
            );                

        maxResidualsNorm_[interfaceI] = 0;

        maxIntsDisplsNorm_[interfaceI] = 0;

        interfacesPointsDispls_[interfaceI] =
            vectorField
            (
                fluidZone.nPoints(),
                vector::zero
            );

        interfacesPointsDisplsPrev_ =
            vectorField
            (
                fluidZone.nPoints(),
                vector::zero
            );
            
    }
}


void Foam::fluidSolidIbInterface::updateInterpolatorAndGlobalPatches()
{
    if (interfaceToInterfaceList_.empty())
    {
        interfaceToInterfaceList();
    }
    else if (interpolatorUpdateFrequency_ != 1)
    {
        if (((runTime().timeIndex() - 1) % interpolatorUpdateFrequency_) == 0)
        {
            // Clear current interpolators
            interfaceToInterfaceList_.clear();

            // Re-create global patches
            fluid().clearGlobalPatches();
            solid().clearGlobalPatches();
            fluid().makeGlobalPatches(fluidPatchNames_);
            solid().makeGlobalPatches(solidPatchNames_);

            // Re-create interpolators
            interfaceToInterfaceList();
        }
    }
    
}


void Foam::fluidSolidIbInterface::moveFluidMesh()
{
    // Get fluid patch displacement from fluid zone displacement
    // Take care: these are local patch fields not global patch fields

    List<vectorField> fluidPatchesPointsDispls
    (
        nGlobalPatches_, vectorField()
    );

    List<vectorField> fluidPatchesPointsDisplsPrev
    (
        nGlobalPatches_, vectorField()
    );

    scalar maxDelta = 0;

    forAll(fluid().globalPatches(), interfaceI)
    {
        fluidPatchesPointsDispls[interfaceI] =
            fluid().globalPatches()[interfaceI].globalPointToPatch
            (
                fluidZonesPointsDispls()[interfaceI]
            );

        fluidPatchesPointsDisplsPrev[interfaceI] =
            fluid().globalPatches()[interfaceI].globalPointToPatch
            (
                fluidZonesPointsDisplsPrev()[interfaceI]
            );

        // Patch point normals
        const vectorField& n =
            fluid().mesh().boundaryMesh()
            [
                fluid().globalPatches()[interfaceI].patch().index()
            ].pointNormals();

        // Patch deltaCoeffs
        const scalarField fluidZoneDeltaCoeffs
        (
            fluid().globalPatches()[interfaceI].patchFaceToGlobal
            (
                fluidMesh().boundary()
                [
                    fluid().globalPatches()[interfaceI].patch().index()
                ].deltaCoeffs()
            )
        );

        // Zone deltaCoeffs at points
        const scalarField fluidZonePointDeltaCoeffs
        (
            fluid().globalPatches()
            [
                interfaceI
            ].interpolator().faceToPointInterpolate(fluidZoneDeltaCoeffs)
        );

        // Patch deltaCoeffs at points
        const scalarField fluidPatchPointDeltaCoeffs
        (
            fluid().globalPatches()[interfaceI].globalPointToPatch
            (
                fluidZonePointDeltaCoeffs
            )
        );

        const scalar delta =
            gMax
            (
                mag
                (
                    n
                  & (
                        accumulatedFluidInterfacesDisplacements()[interfaceI]
                      + fluidPatchesPointsDispls[interfaceI]
                      - fluidPatchesPointsDisplsPrev[interfaceI]
                    )
                )*fluidPatchPointDeltaCoeffs
            );

        Info<< "Maximal accumulated displacement of interface " << interfaceI
            << ": " << delta << endl;

        if (delta > maxDelta)
        {
            maxDelta = delta;
        }
    }

    if (maxDelta < interfaceDeformationLimit())
    {
        // Move only interface points
#ifdef OPENFOAMESIORFOUNDATION
        pointField newPoints = fluidMesh().points();
#else
        pointField newPoints = fluidMesh().allPoints();
#endif

        forAll(fluid().globalPatches(), interfaceI)
        {
            const labelList& meshPoints =
                fluid().globalPatches()[interfaceI].globalPatch().meshPoints();

            forAll(fluidPatchesPointsDispls[interfaceI], pointI)
            {
                newPoints[meshPoints[pointI]] +=
                    fluidPatchesPointsDispls[interfaceI][pointI]
                  - fluidPatchesPointsDisplsPrev[interfaceI][pointI];
            }

            twoDPointCorrector twoDCorrector(fluidMesh());
            twoDCorrector.correctPoints(newPoints);

            fluidMesh().movePoints(newPoints);

            // Accumulate interface points displacement
            accumulatedFluidInterfacesDisplacements()[interfaceI] +=
                fluidPatchesPointsDispls[interfaceI]
              - fluidPatchesPointsDisplsPrev[interfaceI];
        }
    }
    else
    {
        // Move whole fluid mesh

        // Check mesh motion solver type

        // PC: it is not good that this is hard-coded
        // A better way is to create an fsi point patch boundary condition that
        // knows how to lookup the motion from the fsi class or similar
        // For now, we will leave it

        // If the motionU field is in the object registry then we assume that
        // the fe motion solver is being used
#ifdef OPENFOAMESIORFOUNDATION
        const bool feMotionSolver = false;
#else
        const bool feMotionSolver =
            fluidMesh().foundObject<tetPointVectorField>("motionU");
#endif

        // If the pointMotionU field is in the object registry then we assume
        // that the fv motion solver is being used
        const bool fvMotionSolver =
            fluidMesh().foundObject<pointVectorField>("pointMotionU");

#ifndef OPENFOAMFOUNDATION
        // Check for RBF motion solver
        bool rbfMotionSolver = false;
        if (fluidMesh().foundObject<motionSolver>("dynamicMeshDict"))
        {
            rbfMotionSolver = isA<RBFMeshMotionSolver>
            (
                fluidMesh().lookupObject<motionSolver>("dynamicMeshDict")
            );
        }
#endif

        // Set motion on FSI interface
        if (feMotionSolver)
        {
#ifdef OPENFOAMESIORFOUNDATION
            notImplemented("Not implemented for this version of OpenFOAM/FOAM");
#else
            tetPointVectorField& motionU =
                const_cast<tetPointVectorField&>
                (
                    fluidMesh().objectRegistry::
                    lookupObject<tetPointVectorField>
                    (
                        "motionU"
                    )
                );

            forAll(fluid().globalPatches(), interfaceI)
            {
                fixedValueTetPolyPatchVectorField& motionUFluidPatch =
                    refCast<fixedValueTetPolyPatchVectorField>
                    (
                        motionU.boundaryField()[fluidPatchIndices()[interfaceI]]
                    );

                tetPolyPatchInterpolation tppi
                (
                    refCast<const faceTetPolyPatch>(motionUFluidPatch.patch())
                );

                motionUFluidPatch ==
                    tppi.pointToPointInterpolate
                    (
                        fluidPatchesPointsDispls[interfaceI]
                      - fluidPatchesPointsDisplsPrev[interfaceI]
                    )/fluid().runTime().deltaT().value();
            }
#endif
        }
        else if (fvMotionSolver)
        {
            pointVectorField& motionU =
                const_cast<pointVectorField&>
                (
                    fluidMesh().objectRegistry::
                    lookupObject<pointVectorField>
                    (
                        "pointMotionU"
                    )
                );

            forAll(fluid().globalPatches(), interfaceI)
            {
                fixedValuePointPatchVectorField& motionUFluidPatch =
                    refCast<fixedValuePointPatchVectorField>
                    (
#ifdef OPENFOAMESIORFOUNDATION
                        motionU.boundaryFieldRef()
                        [
                            fluidPatchIndices()[interfaceI]
                        ]
#else
                        motionU.boundaryField()[fluidPatchIndices()[interfaceI]]
#endif
                    );

                motionUFluidPatch ==
                    (
                        fluidPatchesPointsDispls[interfaceI]
                      - fluidPatchesPointsDisplsPrev[interfaceI]
                    )/fluid().runTime().deltaT().value();
            }
        }
#ifndef OPENFOAMESIORFOUNDATION
        else if (isA<newSubsetMotionSolverFvMesh>(fluidMesh()))
        {
            newSubsetMotionSolverFvMesh& dynMesh =
                refCast<newSubsetMotionSolverFvMesh>
                (
                    fluidMesh()
                );

            const fvMesh& subMesh = dynMesh.subsetMesh().subMesh();

            const bool fvMotionSolver =
                subMesh.foundObject<pointVectorField>("pointMotionU");

            // Info << subMesh.boundaryMesh() << endl;

            if (fvMotionSolver)
            {
                pointVectorField& motionU =
                    const_cast<pointVectorField&>
                    (
                        subMesh.objectRegistry::
                        lookupObject<pointVectorField>
                        (
                            "pointMotionU"
                        )
                    );

                forAll(fluid().globalPatches(), interfaceI)
                {
                    fixedValuePointPatchVectorField& motionUFluidPatch =
                        refCast<fixedValuePointPatchVectorField>
                        (
                            motionU.boundaryField()
                            [
                                fluidPatchIndices()[interfaceI]
                            ]
                        );

                    motionUFluidPatch ==
                    (
                        fluidPatchesPointsDispls[interfaceI]
                      - fluidPatchesPointsDisplsPrev[interfaceI]
                    )/fluid().runTime().deltaT().value();
                }
            }
        }
#endif
#ifndef OPENFOAMFOUNDATION
        else if (rbfMotionSolver)
        {
            // Prepare list of patch motions
            Field<vectorField> motion(fluidMesh().boundaryMesh().size());

            // Initialise all fields to zero
            forAll(fluidMesh().boundaryMesh(), patchI)
            {
                motion[patchI] = vectorField
                (
                    fluidMesh().boundaryMesh()[patchI].size(), vector::zero
                );
            }

            // Loop through all FSI interfaces
            forAll(fluid().globalPatches(), interfaceI)
            {
                // Interpolate the FSI interface point motion to the faces
                const vectorField interfacePatchMotion
                (
                    fluidPatchesPointsDispls[interfaceI]
                  - fluidPatchesPointsDisplsPrev[interfaceI]
                );

                // Create interpolator
                primitivePatchInterpolation interp
                (
                    fluidMesh().boundaryMesh()[fluidPatchIndices()[interfaceI]]
                );

                // Set motion of FSI interface
                motion[fluidPatchIndices()[interfaceI]] =
                    interp.pointToFaceInterpolate(interfacePatchMotion);
            }

            // Set motion field in RBF motion solver
            // Note: take displacement as opposed to velocity
            const_cast<RBFMeshMotionSolver&>
            (
                fluidMesh().lookupObject<RBFMeshMotionSolver>("dynamicMeshDict")
            ).setMotion(motion);
        }
#endif
        else
        {
            FatalErrorIn("fluidSolidIbInterface::moveFluidMesh()")
                << "Problem with fluid mesh motion solver selection"
                << abort(FatalError);
        }

        bool meshChanged = fluidMesh().update();
        reduce(meshChanged, orOp<bool>());
        fluid().fsiMeshUpdate() = true;
        fluid().fsiMeshUpdateChanged() = meshChanged;

        forAll(fluid().globalPatches(), interfaceI)
        {
            accumulatedFluidInterfacesDisplacements()[interfaceI] =
                vectorField
                (
                    accumulatedFluidInterfacesDisplacements()
                    [
                        interfaceI
                    ].size(),
                    vector::zero
                );
        }
    }

    // Move unused fluid mesh points
    // Not needed anymore as globalFaceZones are not used
    // {
    //     vectorField newPoints = fluidMesh().allPoints();
    //     const labelList& fluidZoneMeshPoints =
    //         fluid().globalPatch().globalPatch().meshPoints();
    //     forAll(fluidZonePointsDispl(), pointI)
    //     {
    //         if (fluidZoneMeshPoints[pointI] >= fluidMesh().nPoints())
    //         {
    //             newPoints[fluidZoneMeshPoints[pointI]] +=
    //                 fluidZonePointsDispl()[pointI]
    //               - fluidZonePointsDisplPrev()[pointI];
    //         }
    //     }
    //     twoDPointCorrector twoDCorrector(fluidMesh());
    //     twoDCorrector.correctPoints(newPoints);
    //     fluidMesh().movePoints(newPoints);
    // }
}

vectorField Foam::fluidSolidIbInterface::patchViscousForce(const label patchID) const
{
    // Use the registered patch whose triFacesInMesh ordering is captured by
    // updateForce().  Constructing a second patch here can produce a different
    // local triangle order after motion and attach pressures to the wrong face.
    const immersedBoundaryFvPatch& ibmesh =
        refCast<const immersedBoundaryFvPatch>
        (
            fluidMesh().boundary()[patchID]
        );
    

    volVectorField& U = const_cast<volVectorField&>
    (
        fluidMesh().lookupObject<volVectorField>("U")
    );

    // Get non-const reference to patch field
    immersedBoundaryFvPatchVectorField& ibpatchfield =
        refCast<immersedBoundaryFvPatchVectorField>
        (
            U.boundaryField()[patchID]
        );

    vectorField pressureForce(ibmesh.ibPolyPatch().ibMesh().size(), vector::zero);
    vectorField viscousForce(ibmesh.ibPolyPatch().ibMesh().size(), vector::zero);
    vectorField pressureMoment(ibmesh.ibPolyPatch().ibMesh().size(), vector::zero);
    vectorField viscousMoment(ibmesh.ibPolyPatch().ibMesh().size(), vector::zero);

    volVectorField field
    (
    	IOobject
        (
            "pressureForce",
            runTime().timeName(),
            fluidMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE             
        ),
        fluidMesh(),
        vector::zero
    );
    
    IOdictionary forceDict
    (
        IOobject
        (
            "forceProperties",
            fluidMesh().time().constant(),
            fluidMesh().time(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE            
        )
    );
    immersedBoundaryForces ibForces("ibForces", fluidMesh(), forceDict);
    //immersedBoundaryForces& ibForce = const_cast<immersedBoundaryForces&>(ibForces);


    ibForces.calcForcesMoment(field,pressureForce, viscousForce, pressureMoment, viscousMoment);

    vectorField allForce(pressureForce.size(), vector::zero);

    forAll(pressureForce,i)
    {
    	allForce[i] = pressureForce[i]+viscousForce[i]; 
    }
    
    return allForce;
}

// Evaluate fluid pressure and viscous tractions on the triangulated immersed
// bridge surface and map them onto the coupled solid boundary patch.
void Foam::fluidSolidIbInterface::updateForce()
{
    // Check if coupling switch needs to be updated
    if (!coupled_)
    {
        updateCoupled();
    }
	
    Info<< "Setting traction on solid interfaces" << endl;
    forceResidualNorm_ = 0;
    for (label interfaceI = 0; interfaceI < nGlobalPatches_; interfaceI++)
    {
	 
	const standAlonePatch& fluidZone = globalploypatch(interfaceI);
	standAlonePatch solidZone =
            solid().globalPatches()[interfaceI].globalPatch();

		//fluid
	faceList zoneFaces(fluidZone.size());

           forAll(zoneFaces,faceI)
		 {		     
		     face faces;
		     faces.setSize(3); 
                    faces= fluidZone[faceI];					
             	     zoneFaces[faceI]=faces;
                }
        pointField zonePoints(fluidZone.points().size());
	    //faceList zoneFaces(nZoneFaces);

        if (zonePoints.size() != fluidPoints()[interfaceI].size())
        {
            FatalErrorIn("fluidSolidIbInterface::updateForce()")
                << "IBM reference/current point count mismatch on interface "
                << interfaceI << ": current=" << zonePoints.size()
                << ", reference=" << fluidPoints()[interfaceI].size()
                << abort(FatalError);
        }

	    forAll(fluidPoints()[interfaceI], procI)
	    {
		    const point curPoint = fluidPoints()[interfaceI][procI];		 		      
		   zonePoints[procI] = curPoint;                
             }

		standAlonePatch fluidNewZone(zoneFaces, zonePoints);

		//solid
	pointField& zonePoints1 = const_cast<pointField&>(solidZone.points());
	    //faceList zoneFaces(nZoneFaces);

	    forAll(solidPoints()[interfaceI], procI)
	    {
		   zonePoints1[procI] = solidPoints()[interfaceI][procI];		  		      
		                
             }
	const standAlonePatch& solidzone1 = solidZone;

	
        // Calculate local traction in triFacesInMesh() order, then assemble it
        // by the immutable triSurface face labels.  The processor owning a
        // triangle may change as the immersed body moves, but the FSI patch
        // topology must not change.
        const immersedBoundaryFvPatch& ibmesh =
            refCast<const immersedBoundaryFvPatch>
            (
                fluidMesh().boundary()[fluidPatchIndices()[interfaceI]]
            );
        const triSurface& triMesh = ibmesh.ibPolyPatch().ibMesh();
        vectorField fluidZoneTotalTraction = patchViscousForce(interfaceI);
        // Force evaluation can refresh the moving-IB classification.  Capture
        // the triangle labels afterwards so they describe the returned force
        // array, rather than the stale pre-update ordering.
        const labelList currentTriFaces(ibmesh.triFacesInMesh());

        if (fluidZoneTotalTraction.size() != currentTriFaces.size())
        {
            FatalErrorIn("fluidSolidIbInterface::updateForce()")
                << "Local IBM force/triangle count mismatch on interface "
                << interfaceI << ": force="
                << fluidZoneTotalTraction.size() << ", triangles="
                << currentTriFaces.size() << abort(FatalError);
        }

        vectorField forceByTri(triMesh.size(), vector::zero);
        scalarField ownersByTri(triMesh.size(), scalar(0));
        forAll(currentTriFaces, faceI)
        {
            const label triI = currentTriFaces[faceI];
            forceByTri[triI] += fluidZoneTotalTraction[faceI];
            ownersByTri[triI] += 1;
        }
        forAll(forceByTri, triI)
        {
            reduce(forceByTri[triI], plusOp<vector>());
            reduce(ownersByTri[triI], plusOp<scalar>());
        }

        const labelList& referenceTriFaces = referenceTriFaces_[interfaceI];
        if (referenceTriFaces.size() != fluidNewZone.size())
        {
            FatalErrorIn("fluidSolidIbInterface::updateForce()")
                << "Reference IBM face-label/patch count mismatch on interface "
                << interfaceI << ": labels=" << referenceTriFaces.size()
                << ", faces=" << fluidNewZone.size() << abort(FatalError);
        }

        vectorField finalForce(referenceTriFaces.size(), vector::zero);
        boolList forceAvailable(referenceTriFaces.size(), false);
        label nMissing = 0;
        forAll(referenceTriFaces, faceI)
        {
            const label triI = referenceTriFaces[faceI];
            if (ownersByTri[triI] > SMALL)
            {
                finalForce[faceI] = forceByTri[triI]/ownersByTri[triI];
                forceAvailable[faceI] = true;
            }
            else
            {
                ++nMissing;
            }
        }

        // Rarely, a triangle centre lies exactly on a processor boundary and
        // the geometric owner search misses it.  Recover its traction from
        // edge-sharing reference triangles instead of dropping the FSI face.
        if (nMissing)
        {
            const label maximumMissingForceTriangles =
                fsiProperties_.lookupOrDefault<label>
                (
                    "maximumMissingForceTriangles",
                    2
                );

            if (nMissing > maximumMissingForceTriangles)
            {
                FatalErrorIn("fluidSolidIbInterface::updateForce()")
                    << "Coupling force-ownership guard triggered on interface "
                    << interfaceI << " at time "
                    << fluidMesh().time().timeName() << ": " << nMissing
                    << " of " << referenceTriFaces.size()
                    << " reference IBM triangles have no current processor "
                    << "owner, permitted maximum="
                    << maximumMissingForceTriangles
                    << ". Refusing to fabricate a distributed load from a "
                    << "large edge-neighbour reconstruction."
                    << abort(FatalError);
            }

            const faceList& referenceFaces = fluidNewZone.localFaces();
            label nRecovered = 0;
            for
            (
                label pass = 0;
                pass < referenceFaces.size() && nRecovered < nMissing;
                ++pass
            )
            {
                label recoveredThisPass = 0;
                forAll(referenceFaces, faceI)
                {
                    if (forceAvailable[faceI])
                    {
                        continue;
                    }

                    vector neighbourForce(vector::zero);
                    label nNeighbours = 0;
                    forAll(referenceFaces, nbrI)
                    {
                        if (!forceAvailable[nbrI])
                        {
                            continue;
                        }

                        label commonPoints = 0;
                        forAll(referenceFaces[faceI], pointI)
                        {
                            forAll(referenceFaces[nbrI], nbrPointI)
                            {
                                if
                                (
                                    referenceFaces[faceI][pointI]
                                 == referenceFaces[nbrI][nbrPointI]
                                )
                                {
                                    ++commonPoints;
                                }
                            }
                        }

                        if (commonPoints >= 2)
                        {
                            neighbourForce += finalForce[nbrI];
                            ++nNeighbours;
                        }
                    }

                    if (nNeighbours)
                    {
                        finalForce[faceI] =
                            neighbourForce/scalar(nNeighbours);
                        forceAvailable[faceI] = true;
                        ++recoveredThisPass;
                    }
                }

                nRecovered += recoveredThisPass;
                if (!recoveredThisPass)
                {
                    break;
                }
            }

            if (Pstream::master())
            {
                WarningIn("fluidSolidIbInterface::updateForce()")
                    << nMissing << " reference IBM triangles had no current "
                    << "processor owner; " << nRecovered
                    << " tractions were reconstructed from edge neighbours"
                    << (nRecovered < nMissing
                      ? "; unrecovered tractions remain zero" : "") << endl;
            }
        }

        // Initialise the solid zone traction field that is to be interpolated
        // from the fluid zone
        vectorField solidZoneTotalTraction(solidZone.size(), vector::zero);
        
        // Transfer the traction field from the fluid interface to the solid
        // interface via conformal 2-triangle-to-quad directMap (default) or
        // non-conformal GGI / RBF mapping.
        const faceList& solidlocalFaces = solidzone1.localFaces();
        const faceList& fluidlocalFaces = fluidNewZone.localFaces();
        const vectorField& fluidlocalPoints = fluidNewZone.localPoints();
        const vectorField& solidlocalPoints = solidzone1.localPoints();

        const word transferMethod = fsiProperties_.lookupOrDefault<word>
        (
            "interfaceTransferMethod", "directMap"
        );

        vectorField mappedFluidTraction(finalForce.size(), vector::zero);

        if (transferMethod == "directMap")
        {
            const scalar referencePointTolSqr = sqr(5e-5);

            forAll(solidlocalFaces, faceI)
            {
                face faces;
                faces.setSize(4);

                forAll(solidlocalFaces[faceI], pI)
                {
                    const point& sp =
                        solidlocalPoints[solidlocalFaces[faceI][pI]];

                    scalar minDistSqr = GREAT;
                    label nearestFluidPoint = -1;

                    forAll(fluidlocalPoints, fluidPointI)
                    {
                        const scalar distSqr = magSqr
                        (
                            fluidlocalPoints[fluidPointI] - sp
                        );

                        if (distSqr < minDistSqr)
                        {
                            minDistSqr = distSqr;
                            nearestFluidPoint = fluidPointI;
                        }
                    }

                    if
                    (
                        nearestFluidPoint < 0
                     || minDistSqr > referencePointTolSqr
                    )
                    {
                        FatalErrorIn("IB mapping")
                            << "Cannot match solid point with ftr mesh; nearest "
                            << "distance=" << Foam::sqrt(minDistSqr)
                            << abort(FatalError);
                    }

                    faces[pI] = nearestFluidPoint;
                }

                label triFaces[2];
                label found = 0;

                forAll(fluidlocalFaces, pI)
                {
                    label k = 0;

                    forAll(faces, i)
                    {
                        forAll(fluidlocalFaces[pI], indexI)
                        {
                            if (faces[i] == fluidlocalFaces[pI][indexI])
                            {
                                k++;
                            }
                        }
                    }

                    if (k == 3)
                    {
                        triFaces[found] = pI;
                        found++;

                        if (found == 2)
                        {
#ifdef OPENFOAMFOUNDATION
                            const scalar area0 = mag
                            (
                                fluidlocalFaces[triFaces[0]].area(fluidlocalPoints)
                            );
                            const scalar area1 = mag
                            (
                                fluidlocalFaces[triFaces[1]].area(fluidlocalPoints)
                            );
#else
                            const scalar area0 = mag
                            (
                                fluidlocalFaces[triFaces[0]].normal(fluidlocalPoints)
                            );
                            const scalar area1 = mag
                            (
                                fluidlocalFaces[triFaces[1]].normal(fluidlocalPoints)
                            );
#endif
                            solidZoneTotalTraction[faceI] =
                            (
                                area0*finalForce[triFaces[0]]
                              + area1*finalForce[triFaces[1]]
                            )/max(area0 + area1, VSMALL);

                            mappedFluidTraction[triFaces[0]] =
                                finalForce[triFaces[0]];
                            mappedFluidTraction[triFaces[1]] =
                                finalForce[triFaces[1]];

                            break;
                        }
                    }
                }
            }
        }
        else
        {
            interfaceToInterfaceList()[interfaceI].transferFacesZoneToZone
            (
                fluidZone,
                solid().globalPatches()[interfaceI].globalPatch(),
                finalForce,
                solidZoneTotalTraction
            );
            mappedFluidTraction = finalForce;
        }

        // Retain configured traction components (full 3-D by default).
        applyComponentMask(solidZoneTotalTraction, couplingTractionMask());

        // Audit the coupled interface force transfer before traction
        // relaxation.  In directMap mode the closed ray-casting surface also
        // contains uncoupled closure caps (e.g. clamped base and symmetry
        // sides), so audit conservation over the coupled interface facets.
        vector unrelaxedFluidForce =
            totalForceOnInterface(fluidNewZone, mappedFluidTraction);
        unrelaxedFluidForce =
            cmptMultiply(unrelaxedFluidForce, couplingTractionMask());
        const vector unrelaxedSolidForce =
            totalForceOnInterface(solidzone1, solidZoneTotalTraction);
        const scalar forceMappingAbsoluteScale =
            fsiProperties_.lookupOrDefault<scalar>
            (
                "forceMappingAbsoluteScale",
                1e-6
            );
        const scalar forceMappingRelativeError =
            mag(unrelaxedSolidForce - unrelaxedFluidForce)
           /max
            (
                forceMappingAbsoluteScale,
                max(mag(unrelaxedFluidForce), mag(unrelaxedSolidForce))
            );
        const scalar maximumForceMappingRelativeError =
            fsiProperties_.lookupOrDefault<scalar>
            (
                "maximumForceMappingRelativeError",
                -1.0
            );

        Info<< "FSI unrelaxed force-mapping audit for interface "
            << interfaceI << ": fluid=" << unrelaxedFluidForce
            << ", solid=" << unrelaxedSolidForce
            << ", relative error=" << forceMappingRelativeError << endl;

        if
        (
            maximumForceMappingRelativeError >= 0.0
         && forceMappingRelativeError > maximumForceMappingRelativeError
        )
        {
            FatalErrorIn("fluidSolidIbInterface::updateForce()")
                << "Coupling force-mapping guard triggered on interface "
                << interfaceI << " at time "
                << fluidMesh().time().timeName() << ": relative resultant "
                << "error=" << forceMappingRelativeError
                << ", permitted maximum="
                << maximumForceMappingRelativeError << "."
                << abort(FatalError);
        }

        // immersedBoundaryForces uses the fluid-domain outward normal, so its
        // pressure term p*n is already the traction exerted by the fluid on
        // the immersed solid.  Unlike faceZonePressureForce(), it must not be
        // negated again here.

        const scalar tractionRelaxationFactor = min
        (
            scalar(1),
            max
            (
                scalar(0),
                fsiProperties_.lookupOrDefault<scalar>
                (
                    "tractionRelaxationFactor",
                    1.0
                )
            )
        );

        if
        (
            tractionRelaxationFactor < 1.0
         && solidZoneTractions_[interfaceI].size()
         == solidZoneTotalTraction.size()
        )
        {
            solidZoneTotalTraction =
                solidZoneTractions_[interfaceI]
              + tractionRelaxationFactor
               *(
                    solidZoneTotalTraction
                  - solidZoneTractions_[interfaceI]
                );

            Info<< "Applied solid-traction relaxation on interface "
                << interfaceI << ": factor="
                << tractionRelaxationFactor << endl;
        }

        scalar interfaceForceResidual = GREAT;
        if
        (
            solidZoneTractions_[interfaceI].size()
         == solidZoneTotalTraction.size()
        )
        {
            const vectorField previousTraction
            (
                solidZoneTractions_[interfaceI]
            );
            const vectorField tractionCorrection
            (
                solidZoneTotalTraction - previousTraction
            );
            scalarField faceAreas(solidlocalFaces.size(), scalar(0));

            forAll(faceAreas, faceI)
            {
#ifdef OPENFOAMFOUNDATION
                faceAreas[faceI] = mag
                (
                    solidlocalFaces[faceI].area(solidlocalPoints)
                );
#else
                faceAreas[faceI] = mag
                (
                    solidlocalFaces[faceI].normal(solidlocalPoints)
                );
#endif
            }

            const scalar correctionNorm = Foam::sqrt
            (
                sum(magSqr(tractionCorrection)*faceAreas)
            );
            const scalar currentNorm = Foam::sqrt
            (
                sum(magSqr(solidZoneTotalTraction)*faceAreas)
            );
            const scalar previousNorm = Foam::sqrt
            (
                sum(magSqr(previousTraction)*faceAreas)
            );

            interfaceForceResidual =
                correctionNorm
               /(0.5*(currentNorm + previousNorm) + SMALL);
        }

        solidZoneTractions_[interfaceI] = solidZoneTotalTraction;
        forceResidualNorm_ = max
        (
            forceResidualNorm_, interfaceForceResidual
        );

        Info<< "FSI traction correction norm for interface " << interfaceI
            << ": " << interfaceForceResidual << endl;

        // Set traction on solid
        if (coupled())
        {
            solid().setTraction
            (
                interfaceI,
                solidPatchIndices()[interfaceI],
                solidZoneTotalTraction
            );
        }

        // Print total force on solid and fluid interfaces
        Info<< "Total force on fluid interface " << interfaceI << ": "
            << totalForceOnInterface(fluidNewZone, mappedFluidTraction) << nl
            << "Total force on solid interface " << interfaceI << ": "
            << totalForceOnInterface(solidzone1, solidZoneTotalTraction) << nl
            << endl;

        // Set interface pressure for elasticWallPressure boundary condition
        const label fluidPatchID = fluidPatchIndices()[interfaceI];
        if
        (
            isA<elasticWallPressureFvPatchScalarField>
            (
                fluid().p().boundaryField()[fluidPatchID]
            )
        )
        {
            scalarField& prevPressure =
                const_cast<elasticWallPressureFvPatchScalarField&>
                (
                    refCast<const elasticWallPressureFvPatchScalarField>
                    (
                        fluid().p().boundaryField()[fluidPatchID]
                    )
                ).prevPressure();

            if (coupled())
            {
                prevPressure = fluid().patchPressureForce(fluidPatchID);
            }
            else
            {
                prevPressure = 0;
            }
        }
    }
}

// Map solid boundary displacements onto the triangulated immersed bridge
// surface and evaluate the outer-coupling displacement residual.
Foam::scalar Foam::fluidSolidIbInterface::updatedispls()
{
    // Maximum residual for all interfaces
    scalar maxResidual = 0;
    interfaceToInterfacelist.clear();
    interfaceToInterfacelist.setSize(nGlobalPatches_);

    for (label interfaceI = 0; interfaceI < nGlobalPatches_; interfaceI++)
    {
	    polyPatchID patchID
	    (
		fluidPatchNames_[interfaceI],
		fluidMesh().boundaryMesh()
	    );
	    const immersedBoundaryFvPatch cibmesh(fluidMesh().boundaryMesh()[patchID.index()],fluidMesh());
            immersedBoundaryFvPatch& ibmesh =
              const_cast<immersedBoundaryFvPatch&>(cibmesh);
              
             const triSurface& triMesh = ibmesh.ibPolyPatch().ibMesh();
            label nZoneFaces = ibmesh.ibPolyPatch().ibMesh().size();
	    label nZonePoints = ibmesh.ibPolyPatch().ibMesh().points().size();
	    /*faceList f(ibmesh.ibPolyPatch().ibMesh().size());

             forAll (ibmesh.ibPolyPatch().ibMesh(), faceI)
             {
                face faces;
                faces.setSize(3);                       
                faces[0]= triMesh[faceI][0];
                faces[1]= triMesh[faceI][1];
                faces[2]= triMesh[faceI][2];
                f[faceI] = faces;
             }
             label n = ibmesh.triFacesInMesh().size();
             faceList finmesh(n);
             Info<<"Constructing triangular faces"<<endl; 
             forAll(ibmesh.triFacesInMesh(),fI)
             {
             	finmesh[fI] = f[ibmesh.triFacesInMesh()[fI]];
             }
             faceListList procPatchFaces(Pstream::nProcs());
              procPatchFaces[Pstream::myProcNo()] = finmesh;
              Pstream::gatherList(procPatchFaces);
              Pstream::scatterList(procPatchFaces);
              
              label num(0); 
              forAll(procPatchFaces,i) { num += procPatchFaces[i].size(); }
              faceList finmeshGather(num);
              
              label idx = 0;
		forAll(procPatchFaces, i)
		{
		    forAll(procPatchFaces[i], j)
		    {
			finmeshGather[idx++] = procPatchFaces[i][j];
		    }
		}
		HashTable<label, label> uniqueFaces(finmeshGather.size());

		DynamicList<face> finmeshUnique;

		forAll(finmeshGather, i)
		{
		    const face& f = finmeshGather[i];

		    label a = f[0], b = f[1], c = f[2];

		    if(a>b) Swap(a,b);
		    if(a>c) Swap(a,c);
		    if(b>c) Swap(b,c);

		    label h = a*73856093 ^ b*19349663 ^ c*83492791;

		    if(!uniqueFaces.found(h))
		    {
			uniqueFaces.insert(h, i);
			finmeshUnique.append(f);
		    }
		}

		faceList finmeshFinal(finmeshUnique.size());

		forAll(finmeshUnique, i)
		{
		    finmeshFinal[i] = finmeshUnique[i];
		}
             Foam::labelHashSet uniqueLabels;
	    forAll(finmeshFinal, faceI)
	    {
		const Foam::face& f = finmeshFinal[faceI];
		forAll(f, pointI)
		{
		    uniqueLabels.insert(f[pointI]);
		}
	    }
		
	    Foam::DynamicList<Foam::label> uniqueLabelList;
	    forAllConstIter(Foam::labelHashSet, uniqueLabels, iter)
	    {
		uniqueLabelList.append(iter.key());
	    }

	    labelList pointlist(uniqueLabelList.shrink());
		
             
             vectorField p(pointlist.size(),vector::zero);
             
             forAll(pointlist,faceI)
             {
             	
             	 p[faceI] = ibmesh.ibPolyPatch().ibMesh().points()[pointlist[faceI]];
             	
             }            
              
	
	    // Record current points and faces to add
	    pointField zonePoints(pointlist.size());
	    //faceList zoneFaces(nZoneFaces);
	    	    
	    forAll(p, procI)
	    {
		    const point& curPoint = p[procI];		  		      
		   zonePoints[procI] = curPoint;                
             }
             
           
            */
	    // All points and faces are collected.  Make a patch

	const standAlonePatch& fluidZone = globalploypatch(interfaceI);
        const standAlonePatch& solidZone =
            solid().globalPatches()[interfaceI].globalPatch();
            
	standAlonePatch solidZone1 =
            solid().globalPatches()[interfaceI].globalPatch();

		//fluid
	faceList zoneFaces(fluidZone.size());

           forAll(zoneFaces,faceI)
		 {		     
		     face faces;
		     faces.setSize(3); 
                    faces= fluidZone[faceI];					
             	     zoneFaces[faceI]=faces;
                }
        pointField zonePoints1(fluidZone.points().size());
	    //faceList zoneFaces(nZoneFaces);
 
	    forAll(fluidPoints()[interfaceI], procI)
	    {
		    const point curPoint = fluidPoints()[interfaceI][procI];		  		      
		   zonePoints1[procI] = curPoint;                
             }

		standAlonePatch fluidNewZone(zoneFaces, zonePoints1);

		//solid
	pointField& zonePoints2 = const_cast<pointField&>(solidZone1.points());
	    //faceList zoneFaces(nZoneFaces);
	
	    forAll(solidPoints()[interfaceI], procI)
	    {
		   zonePoints2[procI] = solidPoints()[interfaceI][procI];		  		      
		                
             }
	const standAlonePatch& solidzone1 = solidZone1;

   
        ftrpointsdispls_[interfaceI] =
            vectorField
            (
                nZonePoints,
                vector::zero
            );
	
        // Calculate the point displacements of the solid interface
        const vectorField solidZonePointsDisplsAtSolid
        (
            solid().faceZonePointDisplacementIncrement(interfaceI)
        );
                
        vectorField fluidZonePointsDispls
        (
        	fluidZone.points().size(),
        	vector::zero
        );
	
        const word transferMethod = fsiProperties_.lookupOrDefault<word>
        (
            "interfaceTransferMethod", "directMap"
        );

        if (transferMethod == "directMap")
        {
#include "dispmap.H"
        }
        else
        {
            interfaceToInterfaceList()[interfaceI].transferPointsZoneToZone
            (
                solidZone,
                fluidZone,
                solidZonePointsDisplsAtSolid,
                fluidZonePointsDispls
            );
        }

        // Geometry follows both in-plane X/Y solid components.  The force
        // model may remain streamwise-only, but that must not suppress the
        // transverse kinematic motion needed to represent bending correctly.
        applyComponentMask(fluidZonePointsDispls, couplingDisplacementMask());

        if (transferMethod == "directMap")
        {
            // Assemble total pointD for every point of the closed tri-surface
            // directly from the distributed solid mesh.  Using the absolute
            // total displacement prevents per-time-step relaxation errors from
            // building up into a permanent solid/FTR position mismatch.
            const labelList& ibSolidPointAddressing =
                referenceIbSolidPointAddressing_[interfaceI];
            const scalarField& ibSolidPointMultiplicity =
                referenceIbSolidPointMultiplicity_[interfaceI];
            const vectorField& localSolidPointD =
                solid().pointD().internalField();

            if
            (
                ibSolidPointAddressing.size() != nZonePoints
             || ibSolidPointMultiplicity.size() != nZonePoints
            )
            {
                FatalErrorIn("fluidSolidIbInterface::updatedispls()")
                    << "Full-surface solid-point addressing size mismatch on "
                    << "interface " << interfaceI << ": addressing="
                    << ibSolidPointAddressing.size() << ", multiplicity="
                    << ibSolidPointMultiplicity.size() << ", tri-surface points="
                    << nZonePoints << abort(FatalError);
            }

            vectorField fullSurfacePointD(nZonePoints, vector::zero);

            forAll(ibSolidPointAddressing, ibPointI)
            {
                const label solidPointI = ibSolidPointAddressing[ibPointI];

                if (solidPointI >= 0)
                {
                    if (solidPointI >= localSolidPointD.size())
                    {
                        FatalErrorIn("fluidSolidIbInterface::updatedispls()")
                            << "Invalid local solid point " << solidPointI
                            << " for immersed point " << ibPointI
                            << " on interface " << interfaceI
                            << abort(FatalError);
                    }

                    fullSurfacePointD[ibPointI] =
                        localSolidPointD[solidPointI];
                }
            }

            reduce(fullSurfacePointD, FieldSumOp<vector>());

            forAll(fullSurfacePointD, ibPointI)
            {
                fullSurfacePointD[ibPointI] /=
                    ibSolidPointMultiplicity[ibPointI];
            }

            applyComponentMask(fullSurfacePointD, couplingDisplacementMask());
            ftrpointsdispls_[interfaceI] = fullSurfacePointD;
        }

        const vectorField solidZonePointsTotDisplsAtSolid
        (
            solid().faceZonePointDisplacementOld(interfaceI)
        );

        // Initialise point displacement field at fluid interface
        vectorField solidZonePointsTotDispl
        (
            fluidZone.points().size(), vector::zero
        );

        if (transferMethod == "directMap")
        {
#include "dispmap-residual.H"
        }
        else
        {
            interfaceToInterfaceList()[interfaceI].transferPointsZoneToZone
            (
                solidZone,
                fluidZone,
                solidZonePointsTotDisplsAtSolid,
                solidZonePointsTotDispl
            );
        }

        // Include both physical in-plane components in convergence measures.
        applyComponentMask(solidZonePointsTotDispl, couplingDisplacementMask());

        if (transferMethod != "directMap")
        {
            const vectorField mappedTotDispl
            (
                solidZonePointsTotDispl + fluidZonePointsDispls
            );
            const labelList& ibPointAddressing =
                referenceIbPointAddressing_[interfaceI];

            if (ibPointAddressing.size() != ftrpointsdispls_[interfaceI].size())
            {
                FatalErrorIn("fluidSolidIbInterface::updatedispls()")
                    << "IBM point addressing size mismatch on interface "
                    << interfaceI << ": addressing=" << ibPointAddressing.size()
                    << ", tri-surface points="
                    << ftrpointsdispls_[interfaceI].size()
                    << abort(FatalError);
            }

            forAll(ibPointAddressing, ibPointI)
            {
                const label patchPointI = ibPointAddressing[ibPointI];
                ftrpointsdispls_[interfaceI][ibPointI] =
                    mappedTotDispl[patchPointI];
            }
        }

        residualsPrev()[interfaceI] = residuals()[interfaceI];
        residuals()[interfaceI] =
            ftrpointsdispls_[interfaceI] - fluidZonesPointsDispls()[interfaceI];
          

       
        // Bridge-mesh point fields (ftrpointsdispls_, fluidZonesPointsDispls,
        // and residuals) are replicated across MPI ranks on the full closed
        // bridge surface; evaluate Euclidean norms with local sum() so the
        // residual is independent of MPI decomposition.
        const scalar rawResidualL2 =
            Foam::sqrt(sum(magSqr(residuals()[interfaceI])));
        scalar residualNorm1 = rawResidualL2;
        scalar residualNorm2 = rawResidualL2;

        Info<< "FSI raw displacement residual for interface " << interfaceI
            << ": L2=" << rawResidualL2
            << ", max=" << max(mag(residuals()[interfaceI]))
            << ", solid total displacement max="
            << max(mag(ftrpointsdispls_[interfaceI]))
            << ", current FTR total displacement max="
            << max(mag(fluidZonesPointsDispls()[interfaceI])) << endl;

        if (residualNorm1 > maxResidualsNorm_[interfaceI])
        {
            maxResidualsNorm_[interfaceI] = residualNorm1;
        }

        residualNorm1 /= maxResidualsNorm_[interfaceI] + SMALL;

        Info<< "FSI relative residual1 norm for interface " << interfaceI
            << ": " << residualNorm1 << endl;

        interfacesPointsDisplsPrev_[interfaceI] =
            interfacesPointsDispls_[interfaceI];

        interfacesPointsDispls_[interfaceI] =
            fluidZonePointsDispls;

        const scalar intTotDisplNorm =
            Foam::sqrt(sum(magSqr(ftrpointsdispls_[interfaceI])));

        if (intTotDisplNorm > maxIntsDisplsNorm_[interfaceI])
        {
            maxIntsDisplsNorm_[interfaceI] = intTotDisplNorm;
        }

        // Normalize the unrelaxed fixed-point interface displacement residual
        // by peak displacement with a bridge-mesh RMS edge-length floor.
        const pointField& refPts = referenceIbPoints_[interfaceI];
        scalar edgeLenSqrSum = 0.0;
        forAll(triMesh, triI)
        {
            const labelledTri& t = triMesh[triI];
            edgeLenSqrSum += magSqr(refPts[t[1]] - refPts[t[0]]);
            edgeLenSqrSum += magSqr(refPts[t[2]] - refPts[t[1]]);
            edgeLenSqrSum += magSqr(refPts[t[0]] - refPts[t[2]]);
        }
        const scalar rmsEdgeLen =
            (triMesh.size() > 0 && edgeLenSqrSum > VSMALL)
          ? Foam::sqrt(edgeLenSqrSum/scalar(3*triMesh.size()))
          : scalar(0.0);
        const scalar dispScaleFloor =
            Foam::sqrt(scalar(max(label(1), nZonePoints)))*rmsEdgeLen;
        const scalar dispScale =
            max(maxIntsDisplsNorm_[interfaceI], dispScaleFloor);

        residualNorm2 /= dispScale + SMALL;

        Info<< "FSI residual2 norm for interface " << interfaceI
            << ": " << residualNorm2 << endl;

        const scalar residualInterfaceI = residualNorm2;
        maxResidual = max(maxResidual, residualInterfaceI);
        /*
        immersedBoundaryFvPatchVectorField& ibpatchField =
        refCast<immersedBoundaryFvPatchVectorField>
        (
            fluid().U().boundaryField()[patchID.index()]
        );
        const immersedBoundaryPolyPatch& cibpatch =
        refCast<const immersedBoundaryPolyPatch>
        (
            fluidMesh().boundaryMesh()[patchID.index()]
        );

    // Get non-const reference to patch
    immersedBoundaryPolyPatch& ibpatch =
        const_cast<immersedBoundaryPolyPatch&>(cibpatch);
        const vectorField oldIbPoints = ibpatch.ibMesh().points();
        vectorField& newpoints = //ftrpointsdispls()[interfaceI];
          const_cast<vectorField&>(ftrpointsdispls()[interfaceI]);
    
        newpoints += ftrIbSurface_.points();
        
        pointField& points = newpoints;//const_cast<pointField&>(newpoints);
    
        ibpatch.moveTriSurfacePoints
        (
            points
        );
        ibpatchField.refValue() =
        (ibpatch.ibMesh().coordinates() - oldIbPoints)/
        fluidMesh().time().deltaT().value();*/
  
    }

    return maxResidual;
}
Foam::tmp<Foam::vectorField> Foam::fluidSolidIbInterface::faceZoneViscousForce
(
    const label interfaceI
) const
{	
    const vectorField patchVF
    (
        patchViscousForce(fluid().globalPatches()[interfaceI].patch().index())
    );
    return patchVF;
    //return patchFaceToGlobal(patchVF,interfaceI);
}


Foam::tmp<Foam::scalarField> Foam::fluidSolidIbInterface::faceZonePressureForce
(
    const label interfaceI
) const
{	
	word fluidTypeName;
        {
            // Read dictionary and ensure it is deleted before the model is
            // created otherwise the dictionary is entered in the database twice
            IOdictionary fluidProperties
            (
                IOobject
                (
                    "fluidProperties",
                    fluidMesh().time().constant(),
                    fluidMesh().time(),
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );

            fluidProperties.lookup("fluidModel")
                >> fluidTypeName;
         }
    if (fluidTypeName=="interDyMIbFluid")
    {
	    const scalarField patchPF
	    (
		patchPressureForceinter(fluid().globalPatches()[interfaceI].patch().index())
	    );
	return patchFaceToGlobal(patchPF,interfaceI);
    }
    else
    {
    	const scalarField patchPF
        (
          patchPressureForce(fluid().globalPatches()[interfaceI].patch().index())
        );
        return patchFaceToGlobal(patchPF,interfaceI);
    }
    
}


const Foam::labelList& Foam::fluidSolidIbInterface::pointToGlobalAddr(label interfaceI) const
{
    if (!pointToGlobalAddrPtr_)
    {
        const standAlonePatch& fluidZone1 = globalploypatch(interfaceI);
    }
    return *pointToGlobalAddrPtr_;
}


const Foam::labelList& Foam::fluidSolidIbInterface::faceToGlobalAddr(label interfaceI) const
{
    if (!faceToGlobalAddrPtr_)
    {
        const standAlonePatch& fluidZone2 = globalploypatch(interfaceI);
    }

    return *faceToGlobalAddrPtr_;
}


template<class Type>
Foam::tmp<Foam::Field<Type> > Foam::fluidSolidIbInterface::patchFaceToGlobal
(
    const Field<Type>& pField,label interfaceI
) const
{
	const standAlonePatch& fluidZone3 = globalploypatch(interfaceI);
    /*if (pField.size() != fluid().globalPatches()[interfaceI].patch().size())
    {
        FatalErrorIn
        (
            "tmp<Field<Type> > globalPolyPatch::patchFaceToGlobal\n"
            "(\n"
            "    const Field<Type>& pField\n"
            ") const"
        )   << "Patch field does not correspond to patch faces.  Patch size: "
            << fluid().globalPatches()[interfaceI].patch().size() << " field size: " << pField.size()
            << abort(FatalError);
    }*/

    tmp<Field<Type> > tgField
    (
        new Field<Type>(fluidZone3.size(), pTraits<Type>::zero)
    );
#ifdef OPENFOAMESIORFOUNDATION
    Field<Type>& gField = tgField.ref();
#else
    Field<Type>& gField = tgField();
#endif

    if (Pstream::parRun())
    {
        const labelList& addr = faceToGlobalAddr(interfaceI);

        forAll (addr, i)
        {
            gField[addr[i]] = pField[i];
        }

        // Global comm
        reduce(gField, FieldSumOp<Type>());
    }
    else
    {
        gField = pField;
    }

    return tgField;
}

/*tmp<vectorField> Foam::fluidSolidIbInterface::patchViscousForce(const label patchID) const
{
    const immersedBoundaryFvPatch cibmesh(fluidMesh().boundaryMesh()[patchID],fluidMesh());
    	  immersedBoundaryFvPatch& ibmesh =
              const_cast<immersedBoundaryFvPatch&>(cibmesh);
    
    
    volVectorField& U = const_cast<volVectorField&>
    (
        fluidMesh().lookupObject<volVectorField>("U")
    );

    // Get non-const reference to patch field
    immersedBoundaryFvPatchVectorField& ibpatchfield =
        refCast<immersedBoundaryFvPatchVectorField>
        (
            U.boundaryField()[patchID]
        );

    vectorField pressureForce(ibmesh.ibPolyPatch().ibMesh().size(), vector::zero);
    vectorField viscousForce(ibmesh.ibPolyPatch().ibMesh().size(), vector::zero);
    vectorField pressureMoment(ibmesh.ibPolyPatch().ibMesh().size(), vector::zero);
    vectorField viscousMoment(ibmesh.ibPolyPatch().ibMesh().size(), vector::zero);
 
    volVectorField field
    (
    	IOobject
        (
            "pressureForce",
            runTime().timeName(),
            fluidMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE             
        ),
        fluidMesh(),
        vector::zero
    );
    
    IOdictionary forceDict
    (
        IOobject
        (
            "forceProperties",
            fluidMesh().time().constant(),
            fluidMesh().time(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE            
        )
    );
    immersedBoundaryForces ibForces("ibForces", fluidMesh(), forceDict);
    //immersedBoundaryForces& ibForce = const_cast<immersedBoundaryForces&>(ibForces);


    ibForces.calcForcesMoment(field,pressureForce, viscousForce, pressureMoment, viscousMoment);
    
    return viscousForce;
    /*List<scalar> l;
    l.setSize(ibmesh.ibCells().size());
    forAll(ibmesh.ibCells(),I)
    {
    	int n = 0;
    	forAll(ibmesh.ibFaces(),faceI)
    	{
    		if(ibmesh.ibCells()[I] == fluidMesh().owner()[ibmesh.ibFaces()[faceI]])
    		{
    			n=n+1;
    		}
    	}
    	l[I] = n;
    }
    forAll(ibmesh.ibFaces(),faceI)
    {  
    	for(int i = 0;i<ibmesh.ibCells().size();i++)
    	{
      	   if(fluidMesh().owner()[ibmesh.ibFaces()[faceI]] == ibmesh.ibCells()[i])      	   	
    	   {
                //u[faceI] = fluid().U().internalField()[fluidMesh().owner()[ibmesh.ibFaces()[faceI]]]/l[i];
                u[faceI] = ibpatchfield.ibGrad()[i];
                break;
           }
     	}
    }
    
#ifdef OPENFOAMESIORFOUNDATION
    tvF.ref() =
#else
    tvF() =
#endif
        rho_.value()*nu_.value()*u;//.snGrad();
    return tvF;*
}*/


tmp<vectorField> Foam::fluidSolidIbInterface::patch_pressureForce(const label patchID) const
{
    const immersedBoundaryFvPatch cibmesh(fluidMesh().boundaryMesh()[patchID],fluidMesh());
    	  immersedBoundaryFvPatch& ibmesh =
              const_cast<immersedBoundaryFvPatch&>(cibmesh);
    
    
    volVectorField& U = const_cast<volVectorField&>
    (
        fluidMesh().lookupObject<volVectorField>("U")
    );

    // Get non-const reference to patch field
    immersedBoundaryFvPatchVectorField& ibpatchfield =
        refCast<immersedBoundaryFvPatchVectorField>
        (
            U.boundaryField()[patchID]
        );

    vectorField pressureForce(ibmesh.ibPolyPatch().ibMesh().size(), vector::zero);
    vectorField viscousForce(ibmesh.ibPolyPatch().ibMesh().size(), vector::zero);
    vectorField pressureMoment(ibmesh.ibPolyPatch().ibMesh().size(), vector::zero);
    vectorField viscousMoment(ibmesh.ibPolyPatch().ibMesh().size(), vector::zero);
 
    volVectorField field
    (
    	IOobject
        (
            "pressureForce",
            runTime().timeName(),
            fluidMesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE             
        ),
        fluidMesh(),
        vector::zero
    );
    
    IOdictionary forceDict
    (
        IOobject
        (
            "forceProperties",
            fluidMesh().time().constant(),
            fluidMesh().time(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE            
        )
    );
    immersedBoundaryForces ibForces("ibForces", fluidMesh(), forceDict);
    //immersedBoundaryForces& ibForce = const_cast<immersedBoundaryForces&>(ibForces);


    ibForces.calcForcesMoment(field,pressureForce, viscousForce, pressureMoment, viscousMoment);
    vectorField allForce(pressureForce.size(), vector::zero);
    forAll(pressureForce,i)
    {
    	allForce[i] = pressureForce[i]+viscousForce[i]; 
    }
    return allForce;
}


tmp<scalarField> Foam::fluidSolidIbInterface::patchPressureForce(const label patchID) const
{
    const immersedBoundaryFvPatch cibmesh(fluidMesh().boundaryMesh()[patchID],fluidMesh());
    	  immersedBoundaryFvPatch& ibmesh =
              const_cast<immersedBoundaryFvPatch&>(cibmesh);
    tmp<scalarField> tpF
    (
        new scalarField(ibmesh.ibFaces().size(), 0)
    );

    scalarField p(ibmesh.ibFaces().size(), 0);
    
    List<scalar> k;
    k.setSize(ibmesh.ibCells().size());
    forAll(ibmesh.ibCells(),I)
    {
    	int n = 0;
    	forAll(ibmesh.ibFaces(),faceI)
    	{
    		if(ibmesh.ibCells()[I] == fluidMesh().owner()[ibmesh.ibFaces()[faceI]])
    		{
    			n=n+1;
    		}
    	}
    	k[I] = n;
    }
    forAll(ibmesh.ibFaces(),faceI)
    {  
    	for(int i = 0;i<ibmesh.ibCells().size();i++)
    	{
      	   if(fluidMesh().owner()[ibmesh.ibFaces()[faceI]] == ibmesh.ibCells()[i])      	   	
    	   {
                p[faceI] = fluid().p().internalField()[fluidMesh().owner()[ibmesh.ibFaces()[faceI]]]/k[i];
                break;
           }
     	}
    }
    

#ifdef OPENFOAMESIORFOUNDATION
    tpF.ref() =
#else
    tpF() =
#endif
        rho_.value()*p;

    return tpF;
}

tmp<scalarField> Foam::fluidSolidIbInterface::patchPressureForceinter(const label patchID) const
{
    const immersedBoundaryFvPatch cibmesh(fluidMesh().boundaryMesh()[patchID],fluidMesh());
    	  immersedBoundaryFvPatch& ibmesh =
              const_cast<immersedBoundaryFvPatch&>(cibmesh);
    tmp<scalarField> tpF
    (
        new scalarField(ibmesh.ibFaces().size(), 0)
    );
    scalarField p(ibmesh.ibFaces().size(), 0);
    
    List<scalar> k;
    k.setSize(ibmesh.ibCells().size());
    forAll(ibmesh.ibCells(),I)
    {
    	int n = 0;
    	forAll(ibmesh.ibFaces(),faceI)
    	{
    		if(ibmesh.ibCells()[I] == fluidMesh().owner()[ibmesh.ibFaces()[faceI]])
    		{
    			n=n+1;
    		}
    	}
    	k[I] = n;
    }
    forAll(ibmesh.ibFaces(),faceI)
    {  
    	for(int i = 0;i<ibmesh.ibCells().size();i++)
    	{
      	   if(fluidMesh().owner()[ibmesh.ibFaces()[faceI]] == ibmesh.ibCells()[i])      	   	
    	   {
                p[faceI] = fluid().p().internalField()[fluidMesh().owner()[ibmesh.ibFaces()[faceI]]]/k[i];
                break;
           }
     	}
    }
    

#ifdef OPENFOAMESIORFOUNDATION
    tpF.ref() =
#else
    tpF() =
#endif
        p;
        
    return tpF;
}

/*Foam::standAlonePatch& Foam::fluidSolidIbInterface::patch_original(label interfaceI)
{
	const standAlonePatch& fluidZone = globalploypatch(interfaceI);

	faceList zoneFaces(fluidZone.size());

           forAll(zoneFaces,faceI)
		 {		     
		     face faces;
		     faces.setSize(3); 
                    faces= fluidZone[faceI];					
             	     zoneFaces[faceI]=faces;
                }
        pointField zonePoints(fluidZone.points().size());
	    //faceList zoneFaces(nZoneFaces);
 
	    forAll(fluidPoints()[interfaceI], procI)
	    {
		    const point curPoint = fluidPoints()[interfaceI][procI];		  		      
		   zonePoints[procI] = curPoint;                
             }

	fluidOriginal_ = new standAlonePatch(zoneFaces, zonePoints);
	return *fluidOriginal_;

}*/
faceList Foam::fluidSolidIbInterface::overfaceset(label interfaceI)
{
           polyPatchID patchID
	    (
		fluidPatchNames_[interfaceI],
		fluidMesh().boundaryMesh()
	    );
	    const immersedBoundaryFvPatch cibmesh(fluidMesh().boundaryMesh()[patchID.index()],fluidMesh());
            immersedBoundaryFvPatch& ibmesh =
              const_cast<immersedBoundaryFvPatch&>(cibmesh);
              
             const triSurface& triMesh = ibmesh.ibPolyPatch().ibMesh();
             
             
            label nZoneFaces = ibmesh.ibPolyPatch().ibMesh().size();
	    //label nZonePoints = ibmesh.ibPolyPatch().ibMesh().points().size();
	    
	    faceList f(ibmesh.ibPolyPatch().ibMesh().size());
		
             forAll (ibmesh.ibPolyPatch().ibMesh(), faceI)
             {
                face faces;
                faces.setSize(3);                       
                faces[0]= triMesh[faceI][0];
                faces[1]= triMesh[faceI][1];
                faces[2]= triMesh[faceI][2];
                f[faceI] = faces;
             }
             
             faceList finmesh(ibmesh.triFacesInMesh().size());
             forAll(ibmesh.triFacesInMesh(),fI)
             {
             	finmesh[fI] = f[ibmesh.triFacesInMesh()[fI]];
             }
             faceListList procPatchFaces(Pstream::nProcs());
              procPatchFaces[Pstream::myProcNo()] = finmesh;
              Pstream::gatherList(procPatchFaces);
              Pstream::scatterList(procPatchFaces);
              
              label num(0); 
              forAll(procPatchFaces,i) { num += procPatchFaces[i].size(); }
              faceList finmeshGather(num);
              
              label idx = 0;
		forAll(procPatchFaces, i)
		{
		    forAll(procPatchFaces[i], j)
		    {
			finmeshGather[idx++] = procPatchFaces[i][j];
		    }
		}
             return finmeshGather;
}
const Foam::standAlonePatch& Foam::fluidSolidIbInterface::globalploypatch
(
    label interfaceI
) const
{
    // The FSI mapping requires fixed topology.  Keep the initial global set of
    // immersed triangles and only update the force values as the body moves.
    static HashTable<standAlonePatch*, label> cachedPatches;

    if (cachedPatches.found(interfaceI))
    {
        globalpp_ = cachedPatches[interfaceI];
        return *globalpp_;
    }

    polyPatchID patchID
    (
        fluidPatchNames_[interfaceI],
        fluidMesh().boundaryMesh()
    );
    const immersedBoundaryFvPatch cibmesh
    (
        fluidMesh().boundaryMesh()[patchID.index()],
        fluid().mesh().boundary()
    );
    immersedBoundaryFvPatch& ibmesh =
        const_cast<immersedBoundaryFvPatch&>(cibmesh);

    const triSurface& triMesh = ibmesh.ibPolyPatch().ibMesh();

    // Capture the immutable closed-surface coordinates before any runtime
    // motion.  All subsequent FTR positions are reference + solid pointD.
    referenceIbPoints_[interfaceI] = triMesh.points();

    faceList f(ibmesh.ibPolyPatch().ibMesh().size());
    forAll(ibmesh.ibPolyPatch().ibMesh(), faceI)
    {
        face faces;
        faces.setSize(3);
        faces[0] = triMesh[faceI][0];
        faces[1] = triMesh[faceI][1];
        faces[2] = triMesh[faceI][2];
        f[faceI] = faces;
    }

    labelList triFacesLocal = ibmesh.triFacesInMesh();

    label nTriInMesh = triFacesLocal.size();

    faceList finmesh(nTriInMesh);
    forAll(finmesh, fI)
    {
        finmesh[fI] = f[triFacesLocal[fI]];
    }

    faceListList procPatchFaces(Pstream::nProcs());
    procPatchFaces[Pstream::myProcNo()] = finmesh;
    List<labelList> procPatchFaceLabels(Pstream::nProcs());
    procPatchFaceLabels[Pstream::myProcNo()] = triFacesLocal;
    Pstream::gatherList(procPatchFaces);
    Pstream::scatterList(procPatchFaces);
    Pstream::gatherList(procPatchFaceLabels);
    Pstream::scatterList(procPatchFaceLabels);

    label num(0);
    forAll(procPatchFaces, i) { num += procPatchFaces[i].size(); }
    faceList finmeshGather(num);
    labelList triFacesGather(num);

    label idx = 0;
    forAll(procPatchFaces, i)
    {
        forAll(procPatchFaces[i], j)
        {
            finmeshGather[idx] = procPatchFaces[i][j];
            triFacesGather[idx] = procPatchFaceLabels[i][j];
            ++idx;
        }
    }

    HashTable<label, label> uniqueFaces(finmeshGather.size());
    DynamicList<face> finmeshUnique;
    DynamicList<label> triFacesUnique;

    forAll(finmeshGather, i)
    {
        const face& fc = finmeshGather[i];
        label a = fc[0], b = fc[1], c = fc[2];
        if (a > b) Swap(a, b);
        if (a > c) Swap(a, c);
        if (b > c) Swap(b, c);
        label h = a*73856093 ^ b*19349663 ^ c*83492791;

        if (!uniqueFaces.found(h))
        {
            uniqueFaces.insert(h, i);
            finmeshUnique.append(fc);
            triFacesUnique.append(triFacesGather[i]);
        }
    }

    faceList finmeshFinal(finmeshUnique.size());
    forAll(finmeshUnique, i)
    {
        finmeshFinal[i] = finmeshUnique[i];
    }
    referenceTriFaces_[interfaceI] = labelList(triFacesUnique.shrink());

    labelHashSet uniqueLabels;
    forAll(finmeshFinal, faceI)
    {
        const face& fc = finmeshFinal[faceI];
        forAll(fc, pointI)
        {
            uniqueLabels.insert(fc[pointI]);
        }
    }

    DynamicList<label> uniqueLabelList;
    forAllConstIter(labelHashSet, uniqueLabels, iter)
    {
        uniqueLabelList.append(iter.key());
    }
    labelList pointlist(uniqueLabelList.shrink());

    // Store a stable map from every tri-surface point to the reference global
    // patch.  Points not owned by an initial IB triangle (normally points on a
    // domain boundary) use the nearest reference patch point.
    labelList ibPointAddressing(triMesh.points().size(), -1);
    forAll(pointlist, patchPointI)
    {
        ibPointAddressing[pointlist[patchPointI]] = patchPointI;
    }

    label nNearestMapped = 0;
    forAll(ibPointAddressing, ibPointI)
    {
        if (ibPointAddressing[ibPointI] >= 0)
        {
            continue;
        }

        scalar minDistSqr = GREAT;
        label nearestPatchPoint = -1;
        forAll(pointlist, patchPointI)
        {
            const scalar distSqr = magSqr
            (
                triMesh.points()[ibPointI]
              - triMesh.points()[pointlist[patchPointI]]
            );
            if (distSqr < minDistSqr)
            {
                minDistSqr = distSqr;
                nearestPatchPoint = patchPointI;
            }
        }

        if (nearestPatchPoint < 0)
        {
            FatalErrorIn("fluidSolidIbInterface::globalploypatch()")
                << "Cannot address immersed point " << ibPointI
                << " on interface " << interfaceI
                << abort(FatalError);
        }

        ibPointAddressing[ibPointI] = nearestPatchPoint;
        ++nNearestMapped;
    }
    referenceIbPointAddressing_[interfaceI] = ibPointAddressing;

    // The coupling patch contains only the wetted interface, whereas the
    // closed IB surface also contains the base and front/back caps.  Mapping
    // only patch points leaves cap-interior points at zero displacement and
    // can fold the closed surface.  Address every IB point directly to its
    // corresponding solid-mesh point in the immutable reference geometry.
    const pointIOField solidReferencePoints
    (
        IOobject
        (
            "points",
            solidMesh().time().constant(),
            polyMesh::meshSubDir,
            solidMesh(),
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    labelList ibSolidPointAddressing(triMesh.points().size(), -1);
    scalarField ibSolidPointMultiplicity(triMesh.points().size(), 0.0);
    const scalar solidPointMapTolSqr = sqr(5e-5);

    forAll(triMesh.points(), ibPointI)
    {
        scalar minDistSqr = GREAT;
        label nearestSolidPoint = -1;

        forAll(solidReferencePoints, solidPointI)
        {
            const scalar distSqr = magSqr
            (
                triMesh.points()[ibPointI]
              - solidReferencePoints[solidPointI]
            );

            if (distSqr < minDistSqr)
            {
                minDistSqr = distSqr;
                nearestSolidPoint = solidPointI;
            }
        }

        if
        (
            nearestSolidPoint >= 0
         && minDistSqr <= solidPointMapTolSqr
        )
        {
            ibSolidPointAddressing[ibPointI] = nearestSolidPoint;
            ibSolidPointMultiplicity[ibPointI] = 1.0;
        }
    }

    reduce(ibSolidPointMultiplicity, FieldSumOp<scalar>());

    label nMissingSolidPoints = 0;
    forAll(ibSolidPointMultiplicity, ibPointI)
    {
        if (ibSolidPointMultiplicity[ibPointI] < 0.5)
        {
            ++nMissingSolidPoints;
        }
    }

    const word transferMethod = fsiProperties_.lookupOrDefault<word>
    (
        "interfaceTransferMethod", "directMap"
    );

    if (transferMethod == "directMap" && nMissingSolidPoints)
    {
        FatalErrorIn("fluidSolidIbInterface::globalploypatch()")
            << "Cannot map " << nMissingSolidPoints << " of "
            << triMesh.points().size()
            << " immersed-surface points to the distributed solid mesh on "
            << "interface " << interfaceI << abort(FatalError);
    }

    referenceIbSolidPointAddressing_[interfaceI] = ibSolidPointAddressing;
    referenceIbSolidPointMultiplicity_[interfaceI] =
        ibSolidPointMultiplicity;

    if (Pstream::master())
    {
        Info<< "Full immersed-surface solid-point addressing for interface "
            << interfaceI << ": " << triMesh.points().size() << '/'
            << triMesh.points().size() << " points mapped, maximum MPI "
            << "multiplicity=" << max(ibSolidPointMultiplicity) << endl;
    }

    if (nNearestMapped && Pstream::master())
    {
        Info<< "Mapped " << nNearestMapped
            << " non-owned immersed points to their nearest reference patch "
            << "points on interface " << interfaceI << endl;
    }

    pointField zonePoints(pointlist.size());
    forAll(pointlist, i)
    {
        zonePoints[i] = triMesh.points()[pointlist[i]];
    }

    HashTable<label, label> pointMap(pointlist.size() * 2);
    forAll(pointlist, i)
    {
        pointMap.insert(pointlist[i], i);
    }

    faceList zoneFaces(finmeshFinal.size());
    forAll(zoneFaces, faceI)
    {
        face faces;
        faces.setSize(3);
        forAll(finmeshFinal[faceI], faceII)
        {
            label oldIdx = finmeshFinal[faceI][faceII];
            faces[faceII] = pointMap[oldIdx];
        }
        zoneFaces[faceI] = faces;
    }

    standAlonePatch* newPatch = new standAlonePatch(zoneFaces, zonePoints);
    cachedPatches.insert(interfaceI, newPatch);

    globalpp_ = newPatch;

    return *globalpp_;
}



/*
Foam::scalar Foam::fluidSolidIbInterface::updateResidual()
{
    // Maximum residual for all interfaces
    scalar maxResidual = 0;

    for (label interfaceI = 0; interfaceI < nGlobalPatches_; interfaceI++)
    {
        // Take references to zones
        const standAlonePatch& fluidZone =
            fluid().globalPatches()[interfaceI].globalPatch();
            
        const standAlonePatch& solidZone =
            solid().globalPatches()[interfaceI].globalPatch();

        // Calculate the point displacements of the solid interface
        const vectorField solidZonePointsDisplsAtSolid
        (
            solid().faceZonePointDisplacementIncrement(interfaceI)
        );
        const vectorField solidZonePointsTotDisplsAtSolid
        (
            solid().faceZonePointDisplacementOld(interfaceI)
        );

        // Initialise point displacement field at fluid interface
        vectorField solidZonePointsTotDispl
        (
            solidZonesPointsDispls()[interfaceI].size(), vector::zero
        );

        // Transfer displacement field from the solid to the fluid
        interfaceToInterfaceList()[interfaceI].transferPointsZoneToZone
        (
            solidZone,                              // from zone
            fluidZone,                              // to zone
            solidZonePointsDisplsAtSolid,           // from field
            solidZonesPointsDispls()[interfaceI]    // to field
        );

        interfaceToInterfaceList()[interfaceI].transferPointsZoneToZone
        (
            solidZone,                              // from zone
            fluidZone,                              // to zone
            solidZonePointsTotDisplsAtSolid,        // from field
            solidZonePointsTotDispl                 // to field
        );

        // Update interface residuals
        residualsPrev()[interfaceI] = residuals()[interfaceI];
        residuals()[interfaceI] =
            solidZonesPointsDispls()[interfaceI]
          - fluidZonesPointsDispls()[interfaceI];
	
        // We will use two definitions of residual
        scalar residualNorm1 = Foam::sqrt(gSum(magSqr(residuals()[interfaceI])));
        scalar residualNorm2 = residualNorm1;

        if (residualNorm1 > maxResidualsNorm_[interfaceI])
        {
            maxResidualsNorm_[interfaceI] = residualNorm1;
        }

        residualNorm1 /= maxResidualsNorm_[interfaceI] + SMALL;

        Info<< "FSI relative residual1 norm for interface " << interfaceI
            << ": " << residualNorm1 << endl;

        interfacesPointsDisplsPrev_[interfaceI] =
            interfacesPointsDispls_[interfaceI];

        interfacesPointsDispls_[interfaceI] =
            solidZonesPointsDispls()[interfaceI];

        const vectorField intTotDispl
        (
            interfacesPointsDispls_[interfaceI] + solidZonePointsTotDispl
        );

        const scalar intTotDisplNorm = Foam::sqrt(gSum(magSqr(intTotDispl)));

        if (intTotDisplNorm > maxIntsDisplsNorm_[interfaceI])
        {
            maxIntsDisplsNorm_[interfaceI] = intTotDisplNorm;
        }

        residualNorm2 /= maxIntsDisplsNorm_[interfaceI] + SMALL;

        Info<< "FSI residual2 norm for interface " << interfaceI
            << ": " << residualNorm2 << endl;

        // For this interface, the residual is defined as the minium of
        // residualNorm1 and residualNorm2
        const scalar residualInterfaceI = min(residualNorm1, residualNorm2);

        // Update the maximum residual for all interfaces
        maxResidual = max(maxResidual, residualInterfaceI);
    }

    return maxResidual;
}*/


void Foam::fluidSolidIbInterface::updateMovingWallPressureAcceleration()
{
    forAll(fluid().globalPatches(), interfaceI)
    {
        if
        (
            isA<movingWallPressureFvPatchScalarField>
            (
                fluid().p().boundaryField()[fluidPatchIndices()[interfaceI]]
            )
        )
        {
            Info<< "Setting acceleration at fluid side of the interface"
                << endl;

            // Take references to zones
            const standAlonePatch& fluidZone =
               fluid().globalPatches()[interfaceI].globalPatch();
            const standAlonePatch& solidZone =
               solid().globalPatches()[interfaceI].globalPatch();

            const vectorField solidZoneAcceleration
            (
               solid().faceZoneAcceleration(interfaceI)
            );

            // Initialise the fluid zone acceleration field that is to be
            // interpolated from the solid zone
            vectorField fluidZoneAcceleration(fluidZone.size(), vector::zero);

            // Transfer the field from the fluid interface to the solid
            // interface
            interfaceToInterfaceList()[interfaceI].transferFacesZoneToZone
            (
                solidZone,                // from zone
                fluidZone,                // to zone
                solidZoneAcceleration,    // from field
                fluidZoneAcceleration     // to field
            );

            const vectorField fluidPatchAcceleration
            (
                fluid().globalPatches()
                [
                   interfaceI
                ].globalFaceToPatch(fluidZoneAcceleration)
            );

            const_cast<movingWallPressureFvPatchScalarField&>
            (
                refCast<const movingWallPressureFvPatchScalarField>
                (
                    fluid().p().boundaryField()
                    [
                        fluid().globalPatches()[interfaceI].patch().index()
                    ]
                )
            ).prevAcceleration() = fluidPatchAcceleration;
        }
    }
}


void Foam::fluidSolidIbInterface::updateElasticWallPressureAcceleration()
{
    forAll(fluid().globalPatches(), interfaceI)
    {
        // Set interface acceleration
        if
        (
            isA<elasticWallPressureFvPatchScalarField>
            (
                fluid().p().boundaryField()[fluidPatchIndices()[interfaceI]]
            )
        )
        {
            Info<< "Setting acceleration at fluid side of the interface"
                << endl;

            // Take references to zones
            const standAlonePatch& fluidZone =
               fluid().globalPatches()[interfaceI].globalPatch();
            const standAlonePatch& solidZone =
               solid().globalPatches()[interfaceI].globalPatch();

            const vectorField solidZoneAcceleration
            (
               solid().faceZoneAcceleration(interfaceI)
            );

            // Initialise the fluid zone acceleration field that is to be
            // interpolated from the solid zone
            vectorField fluidZoneAcceleration(fluidZone.size(), vector::zero);

            // Transfer the field from the fluid interface to the solid
            // interface
            interfaceToInterfaceList()[interfaceI].transferFacesZoneToZone
            (
                solidZone,                // from zone
                fluidZone,                // to zone
                solidZoneAcceleration,    // from field
                fluidZoneAcceleration     // to field
            );

            const vectorField fluidPatchAcceleration
            (
                fluid().globalPatches()
                [
                    interfaceI
                ].globalFaceToPatch(fluidZoneAcceleration)
            );

            const_cast<elasticWallPressureFvPatchScalarField&>
            (
                refCast<const elasticWallPressureFvPatchScalarField>
                (
                    fluid().p().boundaryField()
                    [
                        fluid().globalPatches()[interfaceI].patch().index()
                    ]
                )
            ).prevAcceleration() = fluidPatchAcceleration;
        }
    }
}


void Foam::fluidSolidIbInterface::syncFluidZonePointsDispl
(
    List<vectorField>& fluidZonesPointsDispls
)
{
    if (Pstream::parRun())
    {
        for (label interfaceI = 0; interfaceI < nGlobalPatches_; interfaceI++)
        {
            label globalFieldSize = fluidZonesPointsDispls[interfaceI].size();

            reduce(globalFieldSize, maxOp<label>());

            if (fluidZonesPointsDispls[interfaceI].size() != globalFieldSize)
            {
                fluidZonesPointsDispls[interfaceI] =
                    vectorField(globalFieldSize, vector::zero);
            }

            if (!Pstream::master())
            {
                fluidZonesPointsDispls[interfaceI] = vectorField
                (
                    globalFieldSize, vector::zero
                );
            }

            reduce(fluidZonesPointsDispls[interfaceI], FieldSumOp<vector>());

            const labelList& map =
                fluid().globalPatches()
                [
                    interfaceI
                ].globalMasterToCurrentProcPointAddr();

            if (!Pstream::master())
            {
                const vectorField fluidZonePointsDisplGlobal =
                    fluidZonesPointsDispls[interfaceI];

                forAll(fluidZonePointsDisplGlobal, globalPointI)
                {
                    const label localPoint = map[globalPointI];
                    if (localPoint >= 0 && localPoint < fluidZonesPointsDispls[interfaceI].size())
                    {
                        fluidZonesPointsDispls[interfaceI][localPoint] =
                            fluidZonePointsDisplGlobal[globalPointI];
                    }
                }
            }
        }
    }
}
/*void Foam::fluidSolidIbInterface::syncFluidZonePointsDispl
(
    List<vectorField>& fluidZonesPointsDispls
)
{
    // Make sure that displacement on all processors is equal to one
    // calculated on master processor
    if (Pstream::parRun())
    {
        for (label interfaceI = 0; interfaceI < nGlobalPatches_; interfaceI++)
        {
            if (!Pstream::master())
            {
                fluidZonesPointsDispls[interfaceI] = vector::zero;
            }

            // pass to all procs
            reduce(fluidZonesPointsDispls[interfaceI], FieldSumOp<vector>());

            const labelList& map =
                fluid().globalPatches()
                [
                    interfaceI
                ].globalMasterToCurrentProcPointAddr();

            if (!Pstream::master())
            {
                const vectorField fluidZonePointsDisplGlobal =
                    fluidZonesPointsDispls[interfaceI];

                forAll(fluidZonePointsDisplGlobal, globalPointI)
                {
                    const label localPoint = map[globalPointI];

                    fluidZonesPointsDispls[interfaceI][localPoint] =
                        fluidZonePointsDisplGlobal[globalPointI];
                }
            }
        }
    }
}*/

void Foam::fluidSolidIbInterface::writeFields(const Time& runTime)
{
    // A restart of the updated-Lagrangian solid requires both old time levels.
    // The coupling interface shifts them explicitly at the beginning of each
    // time step.  Audit the exact displacement identity before every write and
    // repair D_0_0 if a legacy/restarted field entered with stale values.
    volVectorField& solidD = solid().D();
    volVectorField& solidDD = solid().DD();
    const volVectorField& solidD0 = solidD.oldTime();
    const volVectorField& solidDD0 = solidDD.oldTime();
    volVectorField& solidD00 = solidD.oldTime().oldTime();
    volVectorField& solidDD00 = solidDD.oldTime().oldTime();

    scalar restartHistoryMismatch = 0.0;

    forAll(solidD00.internalField(), cellI)
    {
        restartHistoryMismatch = max
        (
            restartHistoryMismatch,
            mag
            (
                solidD0.internalField()[cellI]
              - solidDD0.internalField()[cellI]
              - solidD00.internalField()[cellI]
            )
        );
    }

    forAll(solidD00.boundaryField(), patchI)
    {
        forAll(solidD00.boundaryField()[patchI], faceI)
        {
            restartHistoryMismatch = max
            (
                restartHistoryMismatch,
                mag
                (
                    solidD0.boundaryField()[patchI][faceI]
                  - solidDD0.boundaryField()[patchI][faceI]
                  - solidD00.boundaryField()[patchI][faceI]
                )
            );
        }
    }

    reduce(restartHistoryMismatch, maxOp<scalar>());

    const scalar restartHistoryTolerance =
        fsiProperties_.lookupOrDefault<scalar>
        (
            "restartHistoryTolerance",
            1e-12
        );

    const bool repairRestartHistory =
        !
        (
            restartHistoryMismatch >= 0.0
         && restartHistoryMismatch <= restartHistoryTolerance
         && restartHistoryMismatch < GREAT
        );

    if (repairRestartHistory)
    {
        solidD00 == solidD0 - solidDD0;

        WarningIn("fluidSolidIbInterface::writeFields(const Time&)")
            << "Repaired inconsistent solid D_0_0 before writing time "
            << runTime.timeName() << ": max identity mismatch="
            << restartHistoryMismatch << ", tolerance="
            << restartHistoryTolerance << endl;
    }

    // Preserve the loaded boundary types and request normal registry output.
    // foam-extend 4.0 can nevertheless leave an already-created D_0_0 or
    // DD_0_0 file untouched when only runTime.write() is used, so both fields
    // are also written explicitly below after the ordinary field write.
    solidD00.writeOpt() = IOobject::AUTO_WRITE;
    solidDD00.writeOpt() = IOobject::AUTO_WRITE;

    Info<< "FSI restart-history check at " << runTime.timeName()
        << ": max|D_0-DD_0-D_0_0|=" << restartHistoryMismatch
        << ", repaired=" << repairRestartHistory << endl;

    // solid calls runTime.write() to write both solid and fluid fields
    // Note: this means if the fluid defines new tmeporary fields within the
    // writeField function then they will not be created/written
    solid().writeFields(runTime);

    const bool wroteSolidD00 = solidD00.write();
    const bool wroteSolidDD00 = solidDD00.write();

    if (!wroteSolidD00 || !wroteSolidDD00)
    {
        FatalErrorIn("fluidSolidIbInterface::writeFields(const Time&)")
            << "Failed to write restart-critical solid history fields at "
            << runTime.timeName() << ": D_0_0=" << wroteSolidD00
            << ", DD_0_0=" << wroteSolidDD00 << abort(FatalError);
    }

    Info<< "FSI explicit solid old-old write at " << runTime.timeName()
        << ": D_0_0=" << wroteSolidD00
        << ", DD_0_0=" << wroteSolidDD00 << endl;
}

// ************************************************************************* //
