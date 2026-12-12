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

Author
    Original neoHookeanElastic law:
        Philip Cardiff, UCD.  All rights reserved.
    Modified for waveFlexIbFoam by:
        Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University (2026).

\*---------------------------------------------------------------------------*/

#include "neoHookeanElasticV4Safe.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    defineTypeNameAndDebug(neoHookeanElasticV4Safe, 0);
    addToRunTimeSelectionTable
    (
        mechanicalLaw,
        neoHookeanElasticV4Safe,
        nonLinGeomMechLaw
    );
}

Foam::neoHookeanElasticV4Safe::neoHookeanElasticV4Safe
(
    const word& name,
    const fvMesh& mesh,
    const dictionary& dict,
    const nonLinearGeometry::nonLinearType& nonLinGeom
)
:
    mechanicalLaw(name, mesh, dict, nonLinGeom),
    rho_(dict.lookup("rho")),
    mu_("mu", dimPressure, 0.0),
    K_("K", dimPressure, 0.0),
    minimumJacobian_
    (
        dict.lookupOrDefault<scalar>("minimumJacobian", 0.05)
    ),
    lastClampWarningTimeIndex_(-1)
{
    if
    (
        dict.found("E") && dict.found("nu")
     && !dict.found("mu") && !dict.found("K")
    )
    {
        const dimensionedScalar E(dict.lookup("E"));
        const dimensionedScalar nu(dict.lookup("nu"));

        mu_ = E/(2.0*(1.0 + nu));

        if (planeStress())
        {
            K_ = nu*E/((1.0 + nu)*(1.0 - nu)) + (2.0/3.0)*mu_;
        }
        else
        {
            K_ =
                nu*E/((1.0 + nu)*(1.0 - 2.0*nu))
              + (2.0/3.0)*mu_;
        }
    }
    else if
    (
        dict.found("mu") && dict.found("K")
     && !dict.found("E") && !dict.found("nu")
    )
    {
        mu_ = dimensionedScalar(dict.lookup("mu"));
        K_ = dimensionedScalar(dict.lookup("K"));
    }
    else
    {
        FatalErrorIn(type())
            << "Either E and nu or mu and K must be specified"
            << abort(FatalError);
    }

    if (!(minimumJacobian_ > SMALL && minimumJacobian_ < 1.0))
    {
        FatalErrorIn(type())
            << "minimumJacobian must lie between 0 and 1; supplied value is "
            << minimumJacobian_ << abort(FatalError);
    }
}


Foam::neoHookeanElasticV4Safe::~neoHookeanElasticV4Safe()
{}


Foam::tmp<Foam::volScalarField> Foam::neoHookeanElasticV4Safe::rho() const
{
    return tmp<volScalarField>
    (
        new volScalarField
        (
            IOobject
            (
                "rhoLaw",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            rho_,
            calculatedFvPatchScalarField::typeName
        )
    );
}


Foam::tmp<Foam::volScalarField> Foam::neoHookeanElasticV4Safe::impK() const
{
    return tmp<volScalarField>
    (
        new volScalarField
        (
            IOobject
            (
                "impK",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            (4.0/3.0)*mu_ + K_
        )
    );
}


Foam::label Foam::neoHookeanElasticV4Safe::boundJacobian
(
    volScalarField& J,
    scalar& rawMinimum
)
{
    label nBounded = 0;
    rawMinimum = GREAT;

    scalarField& internalJ = J.internalField();
    forAll(internalJ, cellI)
    {
        const scalar rawJ = internalJ[cellI];
        if (rawJ < rawMinimum)
        {
            rawMinimum = rawJ;
        }
        if (!(rawJ >= minimumJacobian_ && rawJ < GREAT))
        {
            internalJ[cellI] = minimumJacobian_;
            ++nBounded;
        }
    }

    forAll(J.boundaryField(), patchI)
    {
        scalarField& patchJ = J.boundaryField()[patchI];
        forAll(patchJ, faceI)
        {
            const scalar rawJ = patchJ[faceI];
            if (rawJ < rawMinimum)
            {
                rawMinimum = rawJ;
            }
            if (!(rawJ >= minimumJacobian_ && rawJ < GREAT))
            {
                patchJ[faceI] = minimumJacobian_;
                ++nBounded;
            }
        }
    }

    reduce(rawMinimum, minOp<scalar>());
    reduce(nBounded, sumOp<label>());
    return nBounded;
}


Foam::label Foam::neoHookeanElasticV4Safe::boundJacobian
(
    surfaceScalarField& J,
    scalar& rawMinimum
)
{
    label nBounded = 0;
    rawMinimum = GREAT;

    scalarField& internalJ = J.internalField();
    forAll(internalJ, faceI)
    {
        const scalar rawJ = internalJ[faceI];
        if (rawJ < rawMinimum)
        {
            rawMinimum = rawJ;
        }
        if (!(rawJ >= minimumJacobian_ && rawJ < GREAT))
        {
            internalJ[faceI] = minimumJacobian_;
            ++nBounded;
        }
    }

    forAll(J.boundaryField(), patchI)
    {
        scalarField& patchJ = J.boundaryField()[patchI];
        forAll(patchJ, faceI)
        {
            const scalar rawJ = patchJ[faceI];
            if (rawJ < rawMinimum)
            {
                rawMinimum = rawJ;
            }
            if (!(rawJ >= minimumJacobian_ && rawJ < GREAT))
            {
                patchJ[faceI] = minimumJacobian_;
                ++nBounded;
            }
        }
    }

    reduce(rawMinimum, minOp<scalar>());
    reduce(nBounded, sumOp<label>());
    return nBounded;
}


void Foam::neoHookeanElasticV4Safe::reportBoundedJacobian
(
    const label nBounded,
    const scalar rawMinimum
)
{
    if
    (
        nBounded
     && lastClampWarningTimeIndex_ != mesh().time().timeIndex()
    )
    {
        lastClampWarningTimeIndex_ = mesh().time().timeIndex();
        WarningIn("neoHookeanElasticV4Safe::correct()")
            << "Bounded " << nBounded << " invalid Jacobian values at time "
            << mesh().time().timeName() << "; raw minimum det(F)="
            << rawMinimum << ", bound=" << minimumJacobian_
            << ". The FSI coupling guard will reject this state."
            << endl;
    }
}


void Foam::neoHookeanElasticV4Safe::correct(volSymmTensorField& sigma)
{
    if (updateF(sigma, mu_, K_))
    {
        return;
    }

    volScalarField J(det(F()));
    scalar rawMinimum = GREAT;
    const label nBounded = boundJacobian(J, rawMinimum);
    reportBoundedJacobian(nBounded, rawMinimum);

    const volSymmTensorField bEbar
    (
        pow(J, -2.0/3.0)*symm(F() & F().T())
    );
    const volSymmTensorField s(mu_*dev(bEbar));
    sigma = (1.0/J)*(0.5*K_*(pow(J, 2) - 1)*I + s);
}


void Foam::neoHookeanElasticV4Safe::correct(surfaceSymmTensorField& sigma)
{
    if (updateFf(sigma, mu_, K_))
    {
        return;
    }

    surfaceScalarField J(det(Ff()));
    scalar rawMinimum = GREAT;
    const label nBounded = boundJacobian(J, rawMinimum);
    reportBoundedJacobian(nBounded, rawMinimum);

    const surfaceSymmTensorField bEbar
    (
        pow(J, -2.0/3.0)*symm(Ff() & Ff().T())
    );
    const surfaceSymmTensorField s(mu_*dev(bEbar));
    sigma = (1.0/J)*(0.5*K_*(pow(J, 2) - 1)*I + s);
}

// ************************************************************************* //
