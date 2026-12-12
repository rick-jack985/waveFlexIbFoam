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

Note
    Modified for waveFlexIbFoam by Yuan Gao, Xuchen Liu, Jing Yuan (2026).

\*---------------------------------------------------------------------------*/

#include "twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField.H"
#include "immersedBoundaryWallFunctionFvPatchFields.H"
#include "RASModel.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace incompressible
{
namespace RASModels
{

// Combine moving-wall normal motion with wall-law relative tangential velocity
// in immersed-boundary cells.
void twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::setIbCellValues
(
    const vectorField& ibcValues
) const
{
    const labelList& ibc = ibPatch().ibCells();

    if (ibcValues.size() != ibc.size())
    {
        FatalErrorIn
        (
            "void twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::"
            "setIbCellValues\n"
            "(\n"
            "    const vectorField& ibcValues\n"
            ") const"
        )   << "Size of ibcValues field not equal to the number of IB cells."
            << nl << "ibcValues: " << ibcValues.size()
            << " ibc: " << ibc.size()
            << abort(FatalError);
    }

    // Get non-const access to internal field
    vectorField& psiI = const_cast<vectorField&>(this->internalField());

    if (wallTangentialValue_.empty() || wallMask_.empty())
    {
        immersedBoundaryFvPatchVectorField::setIbCellValues(ibcValues);
    }
    else
    {
        const vectorField& n = ibPatch().ibNormals();
        const vectorField Uwall(this->ibValue());

        forAll (ibcValues, cellI)
        {
            // If mask is set, correct the relative tangential velocity from
            // the wall law while preserving the wall-consistent normal motion;
            // otherwise use the fitted value directly.
            if (wallMask_[cellI])
            {
                const vector& curN = n[cellI];
                const vector relFitted = ibcValues[cellI] - Uwall[cellI];
                const vector relCur = psiI[ibc[cellI]] - Uwall[cellI];

                const scalar relNormal = curN & relFitted;

                vector relTangential = (I - sqr(curN)) & relFitted;
                if (mag(relTangential) <= SMALL)
                {
                    relTangential = (I - sqr(curN)) & relCur;
                }

                const scalar magRelTan = mag(relTangential);
                if (magRelTan > SMALL)
                {
                    relTangential /= magRelTan;
                }
                else
                {
                    relTangential = vector::zero;
                }

                psiI[ibc[cellI]] =
                    Uwall[cellI]
                  + curN*relNormal
                  + relTangential*wallTangentialValue_[cellI];
            }
            else
            {
                psiI[ibc[cellI]] = ibcValues[cellI];
            }
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::
twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    immersedBoundaryFvPatchVectorField(p, iF),
    wallTangentialValue_(),
    tauWall_(),
    wallMask_()
{}


twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::
twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    immersedBoundaryFvPatchVectorField(p, iF, dict),
    wallTangentialValue_(),
    tauWall_(),
    wallMask_()
{}


twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::
twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField
(
    const twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    immersedBoundaryFvPatchVectorField(ptf, p, iF, mapper),
    wallTangentialValue_(),
    tauWall_(),
    wallMask_()
{}


twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::
twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField
(
    const twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField& ewfpsf
)
:
    immersedBoundaryFvPatchVectorField(ewfpsf),
    wallTangentialValue_(),
    tauWall_(),
    wallMask_()
{}


twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::
twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField
(
    const twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField& ewfpsf,
    const DimensionedField<vector, volMesh>& iF
)
:
    immersedBoundaryFvPatchVectorField(ewfpsf, iF),
    wallTangentialValue_(),
    tauWall_(),
    wallMask_()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const vectorField&
twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::wallShearStress() const
{
    if (tauWall_.empty())
    {
        FatalErrorIn
        (
            "const vectorField& "
            "twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::"
            "wallShearStress() const"
        )   << "tauWall not set for IB patch " << patch().name()
            << " for field " << dimensionedInternalField().name()
            << abort(FatalError);
    }

    return tauWall_;
}

Foam::scalarField&
twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::wallTangentialValue() const
{
    // Bugfix 30/OCT/2015 - check if the mesh is moving

    const immersedBoundaryFvPatch& ibFvP =
        immersedBoundaryFvPatchVectorField::ibPatch();
    if
    (
        wallTangentialValue_.empty()
     || (ibFvP.movingIb() || ibFvP.boundaryMesh().mesh().moving())
    )
    {
        wallTangentialValue_.setSize
        (
            this->ibPatch().ibCells().size(),
            0
        );
    }

    return wallTangentialValue_;
}


Foam::vectorField&
twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::tauWall() const
{
    // Bugfix 30/OCT/2015 - check if the mesh is moving

    const immersedBoundaryFvPatch& ibFvP =
        immersedBoundaryFvPatchVectorField::ibPatch();
    if
    (
        tauWall_.empty()
     || (ibFvP.movingIb() || ibFvP.boundaryMesh().mesh().moving())
    )
    {
        tauWall_.setSize
        (
            this->ibPatch().ibCells().size(),
            vector::zero
        );
    }

    return tauWall_;
}


Foam::boolList&
twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::wallMask() const
{
    // Bugfix 30/OCT/2015 - check if the mesh is moving

    const immersedBoundaryFvPatch& ibFvP =
        immersedBoundaryFvPatchVectorField::ibPatch();
    if
    (
        wallMask_.empty()
     || (ibFvP.movingIb() || ibFvP.boundaryMesh().mesh().moving())
    )
    {
        wallMask_.setSize
        (
            this->ibPatch().ibCells().size(),
            false
        );
    }

    return wallMask_;
}


void twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField::
clearWallFunctionTrialState() const
{
    // Before the first fluid trial these caches are empty.  Restore that same
    // condition before every partitioned trial so U.correctBoundaryConditions
    // cannot consume the wall-law result left by an earlier same-time trial.
    wallTangentialValue_.clear();
    tauWall_.clear();
    wallMask_.clear();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchVectorField,
    twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace RASModels
} // End namespace incompressible
} // End namespace Foam

// ************************************************************************* //
