/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     4.0
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
License
    This file is part of waveFlexIbFoam.

    waveFlexIbFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    waveFlexIbFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with waveFlexIbFoam.  If not, see <http://www.gnu.org/licenses/>.

Author
    Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University (2026).

\*---------------------------------------------------------------------------*/

#include "twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField.H"
#include "RASModel.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace incompressible
{
namespace RASModels
{

twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField::
twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    immersedBoundaryWallFunctionFvPatchScalarField(p, iF)
{}


twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField::
twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    immersedBoundaryWallFunctionFvPatchScalarField(p, iF, dict)
{}


twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField::
twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
(
    const twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    immersedBoundaryWallFunctionFvPatchScalarField(ptf, p, iF, mapper)
{}


twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField::
twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
(
    const twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField& ptf
)
:
    immersedBoundaryWallFunctionFvPatchScalarField(ptf)
{}


twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField::
twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
(
    const twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    immersedBoundaryWallFunctionFvPatchScalarField(ptf, iF)
{}


void twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField::
setIbCellValues(const scalarField& ibcValues) const
{
    // Preserve the standard IBM wall/fitted selection first.  foam-extend's
    // generic bound(k) subsequently calls this virtual method; low-y+ fitted
    // values can otherwise reinsert the just-bounded negative k solution.
    immersedBoundaryWallFunctionFvPatchScalarField::setIbCellValues
    (
        ibcValues
    );

    const RASModel& rasModel = db().lookupObject<RASModel>("RASProperties");
    const scalar kFloor = rasModel.k0().value();
    const labelList& ibc = this->ibPatch().ibCells();
    scalarField& kInternal = const_cast<scalarField&>(this->internalField());

    forAll(ibc, ibCellI)
    {
        kInternal[ibc[ibCellI]] =
            max(kInternal[ibc[ibCellI]], kFloor);
    }
}


makePatchTypeField
(
    fvPatchScalarField,
    twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
);

} // End namespace RASModels
} // End namespace incompressible
} // End namespace Foam
