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

Description
    Conservative geometric volume-fraction remap across swept immersed-boundary cells.

Author
    Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University (2026).

\*---------------------------------------------------------------------------*/

#ifndef ibMaskRemap_H
#define ibMaskRemap_H

#include "gaussConvectionScheme.H"
#include "upwind.H"
#include "inletOutletFvPatchFields.H"
#include "IStringStream.H"

namespace Foam
{

inline void ibNeutralIb(volScalarField& f)
{
    forAll(f.mesh().boundary(), patchI)
    {
        if (isA<immersedBoundaryFvPatch>(f.mesh().boundary()[patchI]))
        {
            f.boundaryField().set
            (
                patchI,
                new zeroGradientFvPatchScalarField
                (
                    f.mesh().boundary()[patchI],
                    f.dimensionedInternalField()
                )
            );
        }
    }
}

// Conservative cell-status transition remapping for moving immersed boundaries:
// redistributes liquid volume across shared faces on the union of pre- and
// post-motion active masks before clearing newly covered solid cells, and
// initializes velocity consistently on the updated active mask.
inline void ibMaskRemap
(
    volScalarField& alpha,
    volVectorField& U,
    volScalarField& rho,
    const scalarField& oldMask,
    const volScalarField& newMask,
    const volScalarField& pd,
    const dimensionedScalar& rhoWater,
    const dimensionedScalar& rhoAir
)
{
    const fvMesh& mesh = alpha.mesh();
    const scalarField& V = mesh.V().field();

    label changed = 0;
    label opened = 0;
    label closed = 0;
    forAll(oldMask, i)
    {
        changed += mag(oldMask[i] - newMask[i]) > 0.5;
        opened += (oldMask[i] < 0.5 && newMask[i] > 0.5);
        closed += (oldMask[i] > 0.5 && newMask[i] < 0.5);
    }
    reduce(changed, sumOp<label>());
    reduce(opened, sumOp<label>());
    reduce(closed, sumOp<label>());
    if (!changed)
    {
        return;
    }

    const scalarField alpha0(alpha.internalField());
    const scalarField rho0(rho.internalField());
    const vectorField U0(U.internalField());

    volScalarField unionMask
    (
        IOobject("ibRemapUnion", alpha.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("zero", dimless, 0),
        zeroGradientFvPatchScalarField::typeName
    );
    ibNeutralIb(unionMask);
    forAll(oldMask, i)
    {
        unionMask[i] = max(oldMask[i], newMask[i]);
    }
    unionMask.correctBoundaryConditions();

    surfaceScalarField openFaces
    (
        "ibRemapOpenFaces",
        pos(fvc::interpolate(unionMask) - dimensionedScalar("threshold", dimless, 0.99999))
    );

    wordList types(pd.boundaryField().size(), zeroGradientFvPatchScalarField::typeName);
    forAll(types, patchI)
    {
        if (pd.boundaryField()[patchI].fixesValue())
        {
            types[patchI] = fixedValueFvPatchScalarField::typeName;
        }
    }

    volScalarField q
    (
        IOobject("ibRemapPotential", alpha.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("zero", sqr(dimLength), 0),
        types
    );
    ibNeutralIb(q);

    volScalarField target
    (
        IOobject("ibRemapTarget", alpha.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("zero", dimless, 0)
    );
    forAll(oldMask, i)
    {
        target[i] = oldMask[i] - newMask[i];
    }

    // Solve conservative volume-handoff fluxes on the union mask.
    mesh.schemesDict().setFluxRequired(q.name());
    fvScalarMatrix geoEqn(-fvm::laplacian(openFaces, q));
    geoEqn.source() -= V*target.internalField();

    scalarField fullDiag(geoEqn.diag());
    geoEqn.addBoundaryDiag(fullDiag, 0);

    labelList inactive(mesh.nCells(), -1);
    label nInactive = 0;
    forAll(oldMask, i)
    {
        if (unionMask[i] < 0.5)
        {
            inactive[nInactive++] = i;
            geoEqn.diag()[i] = 1;
        }
        else if (mag(fullDiag[i]) < VSMALL)
        {
            if (mag(target[i]) > 0.5)
            {
                FatalErrorIn("ibMaskRemap")
                    << "Disconnected changing cell has no conservative remap route: "
                    << i << abort(FatalError);
            }
            inactive[nInactive++] = i;
            geoEqn.diag()[i] = 1;
        }
    }
    inactive.setSize(nInactive);
    geoEqn.setValues(inactive, scalarField(nInactive, 0));

    dictionary geoSolver(mesh.solutionDict().solverDict("pcorr"));
    geoSolver.set("solver", word("CG"));
    geoSolver.set("preconditioner", word("DIC"));
    geoEqn.solve(geoSolver);

    surfaceScalarField F("ibRemapVolumeFlux", -geoEqn.flux());
    F *= openFaces;

    scalarField divF(mesh.nCells(), 0.0);
    fvc::surfaceIntegrate(divF, F);
    scalar geometryError = 0;
    forAll(oldMask, i)
    {
        geometryError = max(geometryError, mag(divF[i] - target[i]));
    }
    reduce(geometryError, maxOp<scalar>());
    if (geometryError > 1e-8)
    {
        FatalErrorIn("ibMaskRemap")
            << "Geometric conservation failed during IB mask remap: "
            << geometryError << abort(FatalError);
    }

    volScalarField mappedAlpha
    (
        IOobject("ibRemapAlpha", alpha.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        alpha
    );
    ibNeutralIb(mappedAlpha);
    forAll(types, patchI)
    {
        if (pd.boundaryField()[patchI].fixesValue())
        {
            IStringStream text("type inletOutlet; phi ibRemapVolumeFlux; inletValue uniform 0; value uniform 0;");
            dictionary d(text);
            mappedAlpha.boundaryField().set
            (
                patchI,
                new inletOutletFvPatchScalarField
                (
                    mesh.boundary()[patchI],
                    mappedAlpha.dimensionedInternalField(),
                    d
                )
            );
        }
    }
    mappedAlpha.correctBoundaryConditions();

    // Redistribute liquid fraction across active cells.
    fv::gaussConvectionScheme<scalar> alphaScheme
    (
        mesh,
        F,
        tmp<surfaceInterpolationScheme<scalar> >(new upwind<scalar>(mesh, F))
    );
    fvScalarMatrix alphaEqn(alphaScheme.fvmDiv(F, mappedAlpha));
    forAll(oldMask, i)
    {
        alphaEqn.diag()[i] += newMask[i]*V[i];
        alphaEqn.source()[i] += oldMask[i]*V[i]*alpha0[i];
    }
    forAll(inactive, j)
    {
        alphaEqn.diag()[inactive[j]] = 1;
    }

    dictionary remapSolver(mesh.solutionDict().solverDict("pcorr"));
    remapSolver.set("tolerance", 1e-20);
    remapSolver.set("relTol", 0.0);
    remapSolver.set("maxIter", 2000);
    alphaEqn.setValues(inactive, scalarField(nInactive, 0));
    alphaEqn.solve(remapSolver);

    surfaceScalarField waterF("ibRemapWaterFlux", alphaScheme.flux(F, mappedAlpha));
    surfaceScalarField massF("ibRemapMassFlux", rhoAir*F + (rhoWater - rhoAir)*waterF);

    scalarField mappedRho(mesh.nCells(), 0.0);
    forAll(mappedRho, i)
    {
        mappedRho[i] = rhoAir.value() + (rhoWater.value() - rhoAir.value())*mappedAlpha[i];
    }

    volVectorField mappedU
    (
        IOobject("ibRemapVelocity", alpha.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        U
    );
    forAll(types, patchI)
    {
        if (isA<immersedBoundaryFvPatch>(mesh.boundary()[patchI]))
        {
            mappedU.boundaryField().set
            (
                patchI,
                new zeroGradientFvPatchVectorField
                (
                    mesh.boundary()[patchI],
                    mappedU.dimensionedInternalField()
                )
            );
        }
        else if (pd.boundaryField()[patchI].fixesValue())
        {
            IStringStream text
            (
                "type inletOutlet; phi ibRemapMassFlux; inletValue uniform (0 0 0); value uniform (0 0 0);"
            );
            dictionary d(text);
            mappedU.boundaryField().set
            (
                patchI,
                new inletOutletFvPatchVectorField
                (
                    mesh.boundary()[patchI],
                    mappedU.dimensionedInternalField(),
                    d
                )
            );
        }
    }
    mappedU.correctBoundaryConditions();

    // Transfer velocity onto the updated active mask.
    fv::gaussConvectionScheme<vector> uScheme
    (
        mesh,
        massF,
        tmp<surfaceInterpolationScheme<vector> >(new upwind<vector>(mesh, massF))
    );
    fvVectorMatrix uEqn(uScheme.fvmDiv(massF, mappedU));
    forAll(oldMask, i)
    {
        uEqn.diag()[i] += newMask[i]*V[i]*mappedRho[i];
        uEqn.source()[i] += oldMask[i]*V[i]*rho0[i]*U0[i];
    }
    forAll(inactive, j)
    {
        uEqn.diag()[inactive[j]] = 1;
    }
    uEqn.setValues(inactive, vectorField(nInactive, vector::zero));
    uEqn.solve(remapSolver);

    scalar minAlpha = GREAT;
    scalar maxAlpha = -GREAT;
    forAll(oldMask, i)
    {
        if (newMask[i] > 0.5)
        {
            minAlpha = min(minAlpha, mappedAlpha[i]);
            maxAlpha = max(maxAlpha, mappedAlpha[i]);
        }
    }
    reduce(minAlpha, minOp<scalar>());
    reduce(maxAlpha, maxOp<scalar>());

    if (minAlpha < -1e-3 || maxAlpha > 1.0 + 1e-3)
    {
        FatalErrorIn("ibMaskRemap")
            << "Unbounded conservative remap: [" << minAlpha << ", " << maxAlpha << "]"
            << abort(FatalError);
    }
    if (minAlpha < -1e-8 || maxAlpha > 1.0 + 1e-8)
    {
        forAll(oldMask, i)
        {
            if (newMask[i] > 0.5)
            {
                mappedAlpha[i] = min(scalar(1), max(scalar(0), mappedAlpha[i]));
            }
        }
    }

    if (Pstream::master())
    {
        Info<< "IB conservative mask remap: opened=" << opened
            << " closed=" << closed
            << " geomError=" << geometryError << endl;
    }

    forAll(oldMask, i)
    {
        alpha[i] = newMask[i]*mappedAlpha[i];
        mappedU[i] *= newMask[i];
    }
    alpha.correctBoundaryConditions();
    U == mappedU;
    U.oldTime() == mappedU;
    rho == alpha*rhoWater + (scalar(1) - alpha)*rhoAir;
    rho.oldTime() == rho;
    alpha.oldTime() == alpha;
}

} // End namespace Foam

#endif
