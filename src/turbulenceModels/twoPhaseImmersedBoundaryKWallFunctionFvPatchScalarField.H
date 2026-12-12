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

Class
    Foam::incompressible::RASModels::
    twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField

Description
    Two-phase immersed-boundary turbulent kinetic energy wall-function patch
    field enforcing a lower-bounded RASModel::k0 floor on IB cells.

SourceFiles
    twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField.C

Author
    Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University (2026).

\*---------------------------------------------------------------------------*/

#ifndef twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField_H
#define twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField_H

#include "immersedBoundaryWallFunctionFvPatchFields.H"

namespace Foam
{
namespace incompressible
{
namespace RASModels
{

class twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
:
    public immersedBoundaryWallFunctionFvPatchScalarField
{
protected:

    //- Apply the selected wall/fitted value and then enforce RASModel::k0.
    virtual void setIbCellValues(const scalarField&) const;


public:

    TypeName("twoPhaseImmersedBoundaryKWallFunction");

    twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&
    );

    twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const dictionary&
    );

    twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
    (
        const twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField&,
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const fvPatchFieldMapper&
    );

    twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
    (
        const twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField&
    );

    virtual tmp<fvPatchScalarField> clone() const
    {
        return tmp<fvPatchScalarField>
        (
            new twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
            (
                *this
            )
        );
    }

    twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
    (
        const twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField&,
        const DimensionedField<scalar, volMesh>&
    );

    virtual tmp<fvPatchScalarField> clone
    (
        const DimensionedField<scalar, volMesh>& iF
    ) const
    {
        return tmp<fvPatchScalarField>
        (
            new twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField
            (
                *this,
                iF
            )
        );
    }

    virtual ~twoPhaseImmersedBoundaryKWallFunctionFvPatchScalarField()
    {}
};

} // End namespace RASModels
} // End namespace incompressible
} // End namespace Foam

#endif
