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
    Face-neighbour reduced dynamic pressure seeding for freshly uncovered fluid cells.

Author
    Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University (2026).

\*---------------------------------------------------------------------------*/

#ifndef ibFreshPressure_H
#define ibFreshPressure_H

namespace Foam
{

// Seed newly activated cells (dead -> IB/live) with the mean pd of face
// neighbours that were active at the start of the physical step.
inline void ibSeedFreshPressure
(
    volScalarField& pd,
    const scalarField& oldMask,
    const volScalarField& newMask
)
{
    const fvMesh& mesh = pd.mesh();
    volScalarField oldField
    (
        IOobject("ibFreshOldMask", pd.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE, false),
        mesh,
        dimensionedScalar("zero", dimless, 0)
    );
    oldField.internalField() = oldMask;
    oldField.boundaryField().evaluateCoupled();

    scalarField sumPd(mesh.nCells(), 0.0);
    scalarField weight(mesh.nCells(), 0.0);
    const unallocLabelList& own = mesh.owner();
    const unallocLabelList& nei = mesh.neighbour();

    forAll(nei, faceI)
    {
        const label o = own[faceI];
        const label n = nei[faceI];
        if (oldMask[n] > 0.5)
        {
            sumPd[o] += pd[n];
            weight[o] += 1.0;
        }
        if (oldMask[o] > 0.5)
        {
            sumPd[n] += pd[o];
            weight[n] += 1.0;
        }
    }

    forAll(mesh.boundary(), patchI)
    {
        if (!mesh.boundary()[patchI].coupled())
        {
            continue;
        }
        const scalarField pdN(pd.boundaryField()[patchI].patchNeighbourField());
        const scalarField oldN(oldField.boundaryField()[patchI].patchNeighbourField());
        const unallocLabelList& fc = mesh.boundary()[patchI].faceCells();
        forAll(fc, i)
        {
            if (oldN[i] > 0.5)
            {
                sumPd[fc[i]] += pdN[i];
                weight[fc[i]] += 1.0;
            }
        }
    }

    label nSeeded = 0;
    label nUnresolved = 0;
    forAll(oldMask, i)
    {
        if (!(oldMask[i] < 0.5 && newMask[i] > 0.5))
        {
            continue;
        }
        if (weight[i] > 0.0)
        {
            pd[i] = sumPd[i]/weight[i];
            ++nSeeded;
        }
        else
        {
            ++nUnresolved;
        }
    }
    reduce(nSeeded, sumOp<label>());
    reduce(nUnresolved, sumOp<label>());
    if (nSeeded + nUnresolved > 0 && Pstream::master())
    {
        Info<< "IB fresh-cell pressure seed: seeded=" << nSeeded
            << " unresolved=" << nUnresolved << endl;
    }
}

} // End namespace Foam

#endif
