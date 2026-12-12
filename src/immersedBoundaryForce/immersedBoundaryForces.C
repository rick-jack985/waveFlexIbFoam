/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     4.0
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
License
    This file is part of foam-extend.

    foam-extend is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    foam-extend is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with foam-extend.  If not, see <http://www.gnu.org/licenses/>.

Author
    Hrvoje Jasak.  All rights reserved.
    Modified for waveFlexIbFoam by Yuan Gao, Xuchen Liu, Jing Yuan (2026).

\*---------------------------------------------------------------------------*/

#include "immersedBoundaryForces.H"
#include "immersedBoundaryFvPatch.H"
#include "immersedBoundaryFvPatchFields.H"
#include "immersedBoundaryVelocityWallFunctionFvPatchVectorField.H"
#include "twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "uniformDimensionedFields.H"
#include "dictionary.H"
#include "foamTime.H"

using namespace Foam::incompressible::RASModels;

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(immersedBoundaryForces, 0);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::immersedBoundaryForces::immersedBoundaryForces
(
    const word& name,
    const objectRegistry& obr,
    const dictionary& dict,
    const bool loadFromFiles
)
:
    forces
    (
        name,
        obr,
        dict,
        loadFromFiles
    )
{
    fDName_ = dict.lookupOrDefault<word>("fDName", "fD");
    UName_ = dict.lookupOrDefault<word>("UName", "U");
    pName_ = dict.lookupOrDefault<word>("pName", "p");
    pRef_ = dict.lookupOrDefault<scalar>("pRef", 0);
    rhoName_ = dict.lookupOrDefault<word>("rhoName", "rho");
    CofR_ = dict.lookupOrDefault<vector>("CofR_", vector::zero);
    directForceDensity_ = dict.lookupOrDefault<bool>("directForceDensity", false);
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::immersedBoundaryForces::~immersedBoundaryForces()
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //



void Foam::immersedBoundaryForces::calcForcesMoment
(
    volVectorField& field,
    vectorField& pressureForce,
    vectorField& viscousForce,
    vectorField& pressureMoment,
    vectorField& viscousMoment
) 
{
    const fvMesh& mesh = field.mesh();

    ///pressureForce.internalField() = vector::zero;
    //viscousForce.internalField() = vector::zero;
    //pressureMoment.internalField() = vector::zero;
    //viscousMoment.internalField() = vector::zero;
    

    if (directForceDensity_)
    {
        const volVectorField& fD = obr_.lookupObject<volVectorField>(fDName_);
        forAllConstIter(labelHashSet, patchSet_, iter)
        {
            label patchI = iter.key();

            if
            (
                isA<immersedBoundaryFvPatchVectorField>
                (
                    fD.boundaryField()[patchI]
                )
            )
            {
                const immersedBoundaryFvPatch& ibPatch =
                    refCast<const immersedBoundaryFvPatch>
                    (
                        mesh.boundary()[patchI]
                    );

                const immersedBoundaryFvPatchVectorField& fDpatch =
                    refCast<const immersedBoundaryFvPatchVectorField>
                    (
                        fD.boundaryField()[patchI]
                    );

                const tmp<vectorField> fDTriF = fDpatch.triValue();
                const vectorField& triCf = ibPatch.triCf();
                const vectorField& Sfb = ibPatch.triSf();

                const tmp<vectorField> tSfbTriFInM = ibPatch.renumberField(Sfb);
                const vectorField& SfbTriFInM = tSfbTriFInM();
                const scalarField sA = mag(SfbTriFInM);

                vectorField Md = ibPatch.renumberField(triCf) - CofR_;

                vectorField fN =
                    SfbTriFInM / sA *
                    (SfbTriFInM & ibPatch.renumberField(fDTriF()));

                forAll(fN, cellI)
                {
                    pressureForce[cellI] += fN[cellI];
                }
	
                forAll(Md, cellI)
                {
                    pressureMoment[cellI] += Md[cellI] ^ fN[cellI];
                }

                vectorField fT = sA * ibPatch.renumberField(fDTriF()) - fN;

                forAll(fT, cellI)
                {
                    viscousForce[cellI] += fT[cellI];
                }

                forAll(Md, cellI)
                {
                    viscousMoment[cellI] += Md[cellI] ^ fT[cellI];
                }
            }
        }
    }
    else
    {
        const volVectorField& U = obr_.lookupObject<volVectorField>(UName_);
        const volScalarField& p = obr_.lookupObject<volScalarField>(pName_);
        //const volScalarField& p = obr_.lookupObject<volScalarField>("pd");
	    
        scalar pRefScaled = pRef_ / rho(p);
        forAllConstIter(labelHashSet, patchSet_, iter)
        {
            label patchI = iter.key();

            if
            (
                isA<immersedBoundaryFvPatch>
                (
                    mesh.boundary()[patchI]
                )
            )
            {
                const immersedBoundaryFvPatchScalarField& pPatch =
                    refCast<const immersedBoundaryFvPatchScalarField>
                    (
                        p.boundaryField()[patchI]
                    );

                const immersedBoundaryFvPatch& ibPatch = pPatch.ibPatch();

                const vectorField& triCf = ibPatch.triCf();
                const vectorField& Sfb = ibPatch.triSf();

                const tmp<vectorField> tSfbTriFInM = ibPatch.renumberField(Sfb);
                const vectorField& SfbTriFInM = tSfbTriFInM();
                const scalarField sA = mag(SfbTriFInM);
		
                pressureForce.resize(tSfbTriFInM().size());
                viscousForce.resize(tSfbTriFInM().size());
                vectorField Md = ibPatch.renumberField(triCf) - CofR_;
                vectorField S_A = SfbTriFInM/(sA + VSMALL);

                const immersedBoundaryFvPatchScalarField* pdPatchPtr = NULL;
                if
                (
                    pName_ == "p"
                 && p.dimensions() == dimPressure
                 && obr_.foundObject<volScalarField>("pd")
                 && obr_.foundObject<uniformDimensionedVectorField>("g")
                 && isA<immersedBoundaryFvPatchScalarField>
                    (
                        obr_.lookupObject<volScalarField>("pd")
                            .boundaryField()[patchI]
                    )
                )
                {
                    const volScalarField& pd =
                        obr_.lookupObject<volScalarField>("pd");
                    pdPatchPtr =
                        &refCast<const immersedBoundaryFvPatchScalarField>
                        (
                            pd.boundaryField()[patchI]
                        );

                    bool needPdRefresh = !pdPatchPtr->hasIbSurfaceDensity();
                    reduce(needPdRefresh, orOp<bool>());
                    if (needPdRefresh)
                    {
                        const_cast<volScalarField&>(pd)
                            .correctBoundaryConditions();
                    }
                }

                scalarField pBridgeInM;
                if (pdPatchPtr)
                {
                    const vector gVec =
                        obr_.lookupObject<uniformDimensionedVectorField>("g")
                            .value();
                    const tmp<scalarField> tpdTriF = pdPatchPtr->triValue();
                    const tmp<scalarField> trhoTriF =
                        ibPatch.toTriFaces(pdPatchPtr->ibSurfaceDensity());
                    const tmp<scalarField> tpdInM =
                        ibPatch.renumberField(tpdTriF());
                    const tmp<scalarField> trhoInM =
                        ibPatch.renumberField(trhoTriF());
                    const tmp<vectorField> ttriCfInM =
                        ibPatch.renumberField(triCf);

                    pBridgeInM =
                        tpdInM() + trhoInM()*(gVec & ttriCfInM());
                }
                else
                {
                    const tmp<scalarField> pTriF = pPatch.triValue();
                    pBridgeInM = ibPatch.renumberField(pTriF());
                }

                vectorField pf = S_A * (pBridgeInM - pRefScaled);

                forAll(pf, cellI)
                {
                    pressureForce[cellI] = pf[cellI];
                }

                forAll(Md, cellI)
                {
                    pressureMoment[cellI] = rho(p) * (Md[cellI] ^ pf[cellI]);
                }

                if
                (
                    isA<immersedBoundaryVelocityWallFunctionFvPatchVectorField>
                    (
                        U.boundaryField()[patchI]
                    )
                )
                {
                    const immersedBoundaryVelocityWallFunctionFvPatchVectorField&
                        UPatch = refCast
                        <
                            const
                            immersedBoundaryVelocityWallFunctionFvPatchVectorField
                        >
                        (
                            U.boundaryField()[patchI]
                        );

                    const tmp<vectorField> wallShearStress =
                        ibPatch.toTriFaces(UPatch.wallShearStress());

                    vectorField vf =
                        rho(p) * ibPatch.renumberField(wallShearStress());

                    forAll(vf, cellI)
                    {
                        viscousForce[cellI] = vf[cellI];
                    }

                    forAll(Md, cellI)
                    {
                        viscousMoment[cellI] = Md[cellI] ^ vf[cellI];
                    }
                }
                else if
                (
                    isA
                    <
                        twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField
                    >
                    (
                        U.boundaryField()[patchI]
                    )
                )
                {
                    const twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField&
                        UPatch = refCast
                        <
                            const
                            twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField
                        >
                        (
                            U.boundaryField()[patchI]
                        );

                    scalarField rhoIb
                    (
                        UPatch.wallShearStress().size(),
                        rho(p)
                    );

                    if
                    (
                        pdPatchPtr
                     && pdPatchPtr->ibSurfaceDensity().size() == rhoIb.size()
                    )
                    {
                        rhoIb = pdPatchPtr->ibSurfaceDensity();
                    }
                    else if
                    (
                        obr_.foundObject<volScalarField>("rho")
                     && p.dimensions() == dimPressure
                    )
                    {
                        const volScalarField& rhoField =
                            obr_.lookupObject<volScalarField>("rho");
                        const labelList& ibc = ibPatch.ibCells();
                        forAll(ibc, i)
                        {
                            rhoIb[i] = rhoField.internalField()[ibc[i]];
                        }
                    }

                    const tmp<vectorField> wallShearStress =
                        ibPatch.toTriFaces(rhoIb*UPatch.wallShearStress());

                    const tmp<vectorField> tvf =
                        ibPatch.renumberField(wallShearStress());
                    const vectorField& vf = tvf();

                    forAll(vf, cellI)
                    {
                        viscousForce[cellI] = vf[cellI];
                    }

                    forAll(Md, cellI)
                    {
                        viscousMoment[cellI] = Md[cellI] ^ vf[cellI];
                    }
                }
                else if
                (
                    isA<immersedBoundaryFvPatchVectorField>
                    (
                        U.boundaryField()[patchI]
                    )
                )
                {
                    const immersedBoundaryFvPatchVectorField& UPatch =
                        refCast<const immersedBoundaryFvPatchVectorField>
                        (
                            U.boundaryField()[patchI]
                        );

                    const labelList& ibc = ibPatch.ibCells();
                    scalarField rhoIb(ibc.size(), rho(p));

                    if
                    (
                        pdPatchPtr
                     && pdPatchPtr->ibSurfaceDensity().size() == rhoIb.size()
                    )
                    {
                        rhoIb = pdPatchPtr->ibSurfaceDensity();
                    }
                    else if
                    (
                        obr_.foundObject<volScalarField>("rho")
                     && p.dimensions() == dimPressure
                    )
                    {
                        const volScalarField& rhoField =
                            obr_.lookupObject<volScalarField>("rho");
                        forAll(ibc, i)
                        {
                            rhoIb[i] = rhoField.internalField()[ibc[i]];
                        }
                    }

                    scalarField muIb(ibc.size(), 0.0);
                    bool haveViscosity = false;

                    if (mesh.foundObject<dictionary>("transportProperties"))
                    {
                        const dictionary& transportProperties =
                            mesh.lookupObject<dictionary>
                            (
                                "transportProperties"
                            );

                        if
                        (
                            transportProperties.isDict("phase1")
                         && transportProperties.isDict("phase2")
                        )
                        {
                            const dictionary& phase1Dict =
                                transportProperties.subDict("phase1");
                            const dictionary& phase2Dict =
                                transportProperties.subDict("phase2");
                            const scalar rho1 =
                                dimensionedScalar(phase1Dict.lookup("rho"))
                                    .value();
                            const scalar nu1 =
                                dimensionedScalar(phase1Dict.lookup("nu"))
                                    .value();
                            const scalar rho2 =
                                dimensionedScalar(phase2Dict.lookup("rho"))
                                    .value();
                            const scalar nu2 =
                                dimensionedScalar(phase2Dict.lookup("nu"))
                                    .value();
                            const scalar mu1 = rho1*nu1;
                            const scalar mu2 = rho2*nu2;

                            forAll(ibc, i)
                            {
                                if (mag(rho1 - rho2) > SMALL)
                                {
                                    const scalar alphaIb = min
                                    (
                                        max
                                        (
                                            (rhoIb[i] - rho2)/(rho1 - rho2),
                                            scalar(0)
                                        ),
                                        scalar(1)
                                    );
                                    muIb[i] = alphaIb*mu1 + (1.0 - alphaIb)*mu2;
                                }
                                else
                                {
                                    muIb[i] = rhoIb[i]*nu1;
                                }
                            }
                            haveViscosity = true;
                        }
                        else if (transportProperties.found("nu"))
                        {
                            const dimensionedScalar nu
                            (
                                transportProperties.lookup("nu")
                            );
                            muIb = rhoIb*nu.value();
                            haveViscosity = true;
                        }
                    }

                    if (!haveViscosity && obr_.foundObject<volScalarField>("nu"))
                    {
                        const volScalarField& nuField =
                            obr_.lookupObject<volScalarField>("nu");
                        forAll(ibc, i)
                        {
                            muIb[i] = rhoIb[i]*nuField.internalField()[ibc[i]];
                        }
                        haveViscosity = true;
                    }

                    if (haveViscosity)
                    {
                        const tmp<vectorField> wallShearStress =
                            ibPatch.toTriFaces(muIb*UPatch.ibGrad());
                        const tmp<vectorField> tvf =
                            ibPatch.renumberField(wallShearStress());
                        const vectorField& vf = tvf();

                        forAll(vf, cellI)
                        {
                            viscousForce[cellI] = vf[cellI];
                        }

                        forAll(Md, cellI)
                        {
                            viscousMoment[cellI] = Md[cellI] ^ vf[cellI];
                        }
                    }
                    else
                    {
                        InfoIn
                        (
                            "immersedBoundaryForces::calcForcesMoment() const"
                        )   << "Laminar flow, but cannot find nu.  Skipping"
                            << endl;
                    }
                }
            }
        }
    }
}
    /*---------------------------------------------------------------------------*\
      End of file
    \*---------------------------------------------------------------------------*/
