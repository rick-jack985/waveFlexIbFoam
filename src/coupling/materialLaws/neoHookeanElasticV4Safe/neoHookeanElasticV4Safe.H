/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     4.0
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
License
    This file is part of waveFlexIbFoam (adapted from solids4Foam).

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
    Foam::neoHookeanElasticV4Safe

Description
    Hyperelastic Neo-Hookean mechanical constitutive law (Simo & Hughes, 1998)
    with lower-bounded Jacobian trial-iterate protection during partitioned
    FSI outer iterations, adapted from neoHookeanElastic in solids4Foam.

Author
    Original neoHookeanElastic law:
        Philip Cardiff, UCD.  All rights reserved.
    Modified for waveFlexIbFoam by:
        Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University (2026).

SourceFiles
    neoHookeanElasticV4Safe.C

\*---------------------------------------------------------------------------*/

#ifndef neoHookeanElasticV4Safe_H
#define neoHookeanElasticV4Safe_H

#include "mechanicalLaw.H"
#ifdef OPENFOAMESIORFOUNDATION
    #include "surfaceFields.H"
#endif

namespace Foam
{

class neoHookeanElasticV4Safe
:
    public mechanicalLaw
{
    const dimensionedScalar rho_;
    dimensionedScalar mu_;
    dimensionedScalar K_;
    const scalar minimumJacobian_;
    label lastClampWarningTimeIndex_;

    neoHookeanElasticV4Safe(const neoHookeanElasticV4Safe&);
    void operator=(const neoHookeanElasticV4Safe&);

    label boundJacobian(volScalarField& J, scalar& rawMinimum);
    label boundJacobian(surfaceScalarField& J, scalar& rawMinimum);
    void reportBoundedJacobian(const label nBounded, const scalar rawMinimum);

public:

    TypeName("neoHookeanElasticV4Safe");

    neoHookeanElasticV4Safe
    (
        const word& name,
        const fvMesh& mesh,
        const dictionary& dict,
        const nonLinearGeometry::nonLinearType& nonLinGeom
    );

    virtual ~neoHookeanElasticV4Safe();

    virtual tmp<volScalarField> rho() const;
    virtual tmp<volScalarField> impK() const;
    virtual void correct(volSymmTensorField& sigma);
    virtual void correct(surfaceSymmTensorField& sigma);
};

} // End namespace Foam

#endif

// ************************************************************************* //
