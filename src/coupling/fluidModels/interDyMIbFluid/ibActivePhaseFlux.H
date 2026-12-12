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
    Conservative active-phase VOF flux projection across moving immersed-boundary faces.

Author
    Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University (2026).

\*---------------------------------------------------------------------------*/

#ifndef ibActivePhaseFlux_H
#define ibActivePhaseFlux_H

namespace Foam
{

// Project volumetric face fluxes onto a discretely divergence-free field over
// the active fluid region (live and IB cells) while enforcing zero flux across
// solid-adjacent faces prior to bounded VOF transport.
inline void ibProjectActivePhaseFlux
(
    surfaceScalarField& flow,
    surfaceScalarField& mask,
    const volScalarField& alpha,
    const volScalarField& pd
)
{
    const fvMesh& mesh = alpha.mesh();
    const volScalarField& active = mesh.lookupObject<volScalarField>("cellIbMaskExt");

    // Zero out fluxes on solid-adjacent faces.
    mask = pos(fvc::interpolate(active) - dimensionedScalar("threshold", dimless, 0.99999));
    flow *= mask;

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
        IOobject("ibAlphaPcorr", alpha.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("zero", pd.dimensions(), 0),
        types
    );
    forAll(mesh.boundary(), patchI)
    {
        if (isA<immersedBoundaryFvPatch>(mesh.boundary()[patchI]))
        {
            q.boundaryField().set
            (
                patchI,
                new zeroGradientFvPatchScalarField(mesh.boundary()[patchI], q.dimensionedInternalField())
            );
        }
    }

    // Integrate face fluxes directly so generic IB boundary evaluation does not
    // overwrite divergence values in active IB cells.
    volScalarField rhs
    (
        IOobject("ibAlphaDiv", alpha.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("zero", flow.dimensions()/dimVol, 0)
    );
    rhs.internalField() = 0;
    fvc::surfaceIntegrate(rhs.internalField(), flow);

    surfaceScalarField coeff
    (
        "ibAlphaRau",
        dimensionedScalar("dtOverDensity", dimTime/dimDensity, alpha.time().deltaTValue())*mask
    );
    mesh.schemesDict().setFluxRequired(q.name());

    fvScalarMatrix eqn(fvm::laplacian(coeff, q) == rhs);
    scalarField fullDiag(eqn.diag());
    eqn.addBoundaryDiag(fullDiag, 0);

    labelList dead(mesh.nCells(), -1);
    label nDead = 0;
    forAll(active, cellI)
    {
        if (active[cellI] < 0.5)
        {
            dead[nDead++] = cellI;
            eqn.diag()[cellI] = 1;
        }
        else if (mag(fullDiag[cellI]) < VSMALL)
        {
            if (mag(rhs[cellI]) > 1e-12)
            {
                FatalErrorIn("ibProjectActivePhaseFlux")
                    << "Isolated active cell with nonzero flux: " << cellI
                    << abort(FatalError);
            }
            dead[nDead++] = cellI;
            eqn.diag()[cellI] = 1;
        }
    }
    dead.setSize(nDead);
    eqn.setValues(dead, scalarField(nDead, 0));

    static scalarField prevGuess;
    if (prevGuess.size() == q.internalField().size())
    {
        q.internalField() = prevGuess;
        forAll(dead, i)
        {
            q.internalField()[dead[i]] = 0;
        }
    }
    eqn.solve(mesh.solutionDict().solverDict("pcorr"));
    prevGuess = q.internalField();

    const surfaceScalarField correction(eqn.flux());
    flow -= correction;
    flow *= mask;
}

} // End namespace Foam

#endif
