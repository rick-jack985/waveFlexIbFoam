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

#include "immersedBoundaryAdjustPhi.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "immersedBoundaryFvPatchFields.H"
#include "immersedBoundaryFvsPatchFields.H"
#include "inletOutletFvPatchFields.H"
#include "fvc.H"
#include "syncTools.H"

namespace Foam
{
namespace
{
    const debug::optimisationSwitch enforceWallFlux_
    (
        "immersedBoundaryEnforceWallFlux",
        1
    );
}
}

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

// Enforce moving-wall normal fluxes across active/IB faces and zero flux across
// inactive solid faces so solid motion enters the discrete continuity balance.
void Foam::immersedBoundaryAdjustPhi
(
    surfaceScalarField& phi,
    const volVectorField& U
)
{
    const fvMesh& mesh = phi.mesh();

    // If the mesh is moving, adjustment needs to be calculated on
    // relative fluxes.  HJ, 13/Feb/2009
    if (mesh.moving())
    {
        fvc::makeRelative(phi, U);
    }

    forAll (phi.boundaryField(), patchI)
    {
        const fvPatchVectorField& Up = U.boundaryField()[patchI];

        if (isA<immersedBoundaryFvPatchVectorField>(Up))
        {
            if (Up.fixesValue())
            {
                // Found immersed boundary path which fixes value.
                // Correction is necessary

                // Cast into immersedBoundary types
                const immersedBoundaryFvPatchVectorField& ibU =
                    refCast<const immersedBoundaryFvPatchVectorField>(Up);

                const immersedBoundaryFvPatch& ibPatch = ibU.ibPatch();

                if (enforceWallFlux_)
                {
                    // Impose the moving-wall normal flux on every live/IB
                    // face.  This removes local penetration instead of only
                    // balancing the total flux over the immersed surface.
                    const vectorField wallVelocity
                    (
                        ibPatch.toIbPoints(ibU.refValue())
                    );

                    const labelList& ibFaces = ibPatch.ibFaces();
                    const labelList& ibFaceCells = ibPatch.ibFaceCells();
                    scalarField& phiInternal = phi.internalField();

                    autoPtr<surfaceScalarField> meshPhiPtr;

                    if (mesh.moving())
                    {
                        meshPhiPtr.reset(fvc::meshPhi(U).ptr());
                    }

                    scalar sumCorrection = 0;
                    scalar maxCorrection = 0;
                    label nCorrected = 0;

                    const label nBoundaryFaces =
                        mesh.nFaces() - mesh.nInternalFaces();

                    vectorField coupledWallVelocity
                    (
                        nBoundaryFaces,
                        vector::zero
                    );
                    labelList coupledIbFace(nBoundaryFaces, 0);

                    forAll (ibFaces, faceI)
                    {
                        const label curFace = ibFaces[faceI];
                        const label ibCellI = ibFaceCells[faceI];

                        if (mesh.isInternalFace(curFace))
                        {
                            scalar wallFlux =
                                wallVelocity[ibCellI]
                              & mesh.Sf().internalField()[curFace];

                            if (mesh.moving())
                            {
                                wallFlux -=
                                    meshPhiPtr().internalField()[curFace];
                            }

                            const scalar correction =
                                mag(phiInternal[curFace] - wallFlux);

                            sumCorrection += correction;
                            maxCorrection = max(maxCorrection, correction);
                            nCorrected++;
                            phiInternal[curFace] = wallFlux;
                        }
                        else
                        {
                            const label boundaryFaceI =
                                curFace - mesh.nInternalFaces();

                            // Only the processor side containing the IB cell
                            // has an IB-cell index.  Its wall velocity is sent
                            // to the live-cell side below.
                            if (ibCellI > -1)
                            {
                                coupledWallVelocity[boundaryFaceI] =
                                    wallVelocity[ibCellI];
                            }

                            coupledIbFace[boundaryFaceI] = 1;
                        }
                    }

                    syncTools::syncBoundaryFaceList
                    (
                        mesh,
                        coupledWallVelocity,
                        plusEqOp<vector>(),
                        false
                    );
                    syncTools::syncBoundaryFaceList
                    (
                        mesh,
                        coupledIbFace,
                        maxEqOp<label>(),
                        false
                    );

                    forAll (mesh.boundary(), patchJ)
                    {
                        if (mesh.boundaryMesh()[patchJ].coupled())
                        {
                            scalarField& phip = phi.boundaryField()[patchJ];
                            const vectorField& Sfp =
                                mesh.Sf().boundaryField()[patchJ];
                            const label patchStart =
                                mesh.boundaryMesh()[patchJ].start()
                              - mesh.nInternalFaces();

                            forAll (phip, patchFaceI)
                            {
                                const label boundaryFaceI =
                                    patchStart + patchFaceI;

                                if (coupledIbFace[boundaryFaceI])
                                {
                                    scalar wallFlux =
                                        coupledWallVelocity[boundaryFaceI]
                                      & Sfp[patchFaceI];

                                    if (mesh.moving())
                                    {
                                        wallFlux -=
                                            meshPhiPtr().boundaryField()[patchJ]
                                            [patchFaceI];
                                    }

                                    const scalar correction =
                                        mag(phip[patchFaceI] - wallFlux);

                                    sumCorrection += correction;
                                    maxCorrection =
                                        max(maxCorrection, correction);
                                    nCorrected++;
                                    phip[patchFaceI] = wallFlux;
                                }
                            }
                        }
                    }

                    reduce(sumCorrection, sumOp<scalar>());
                    reduce(maxCorrection, maxOp<scalar>());
                    reduce(nCorrected, sumOp<label>());

                    if (fvMesh::debug)
                    {
                        Info<< "Local immersed-boundary wall flux: corrected "
                            << nCorrected << " faces, sum correction = "
                            << sumCorrection << ", max correction = "
                            << maxCorrection << endl;
                    }

                    continue;
                }

                // Complete immersed boundary triangular surface is present
                // on all processors: no need for parallel reduction

                // Sum the flux through the immersed boundary
                const scalar triFlux = sum(ibU.refValue() & ibPatch.triSf());

                scalarField& phiInternal = phi.internalField();

                scalar fluxIn = 0;
                scalar fluxOut = 0;
                scalar fixedFlux = 0;

                // Get all IB faces
                const labelList& ibFaces = ibPatch.ibFaces();
                const boolList& ibFaceFlips = ibPatch.ibFaceFlips();

                forAll (ibFaces, faceI)
                {
                    const label curFace = ibFaces[faceI];
                    const bool curFlip = ibFaceFlips[faceI];

                    if (mesh.isInternalFace(curFace))
                    {
                        const scalar curFlux = phiInternal[curFace];

                        if (!curFlip)
                        {
                            // Face points out of the live cell
                            if (curFlux >= 0)
                            {
                                // Flux out of the live cell
                                fluxOut += curFlux;
                            }
                            else
                            {
                                // Flux into the live cell
                                fluxIn -= curFlux;
                            }
                        }
                        else
                        {
                            // Face points into the live cell: flip it
                            if (curFlux >= 0)
                            {
                                // Flux into of the live cell
                                fluxIn += curFlux;
                            }
                            else
                            {
                                // Flux out the live cell
                                fluxOut -= curFlux;
                            }
                        }
                    }
                    else
                    {
                        const label patchID =
                            mesh.boundaryMesh().whichPatch(curFace);
                        const label faceID =
                            mesh.boundaryMesh()[patchID].whichFace(curFace);

                        const scalar curFlux =
                            phi.boundaryField()[patchID][faceID];

                        // Note: only coupled patches may carry flux
                        // In order to avoid double summation and
                        // inconsistencies in the correction,
                        // coupled face fluxes will NOT be corrected,
                        // but only accounted for in the summation.
                        if (mesh.boundaryMesh()[patchID].coupled())
                        {
                            // Only do the master side; slave will
                            // be handled on the other side of the couple
                            if (!curFlip)
                            {
                                fixedFlux += curFlux;
                            }
                        }
                    }
                }

                reduce(fluxIn, sumOp<scalar>());
                reduce(fluxOut, sumOp<scalar>());
                reduce(fixedFlux, sumOp<scalar>());

                scalar imbalance = (fluxIn - fluxOut + fixedFlux) - triFlux;

                if (fvMesh::debug)
                {
                    Info<< "triFlux = " << triFlux
                        << " fluxIn = " << fluxIn << " fluxOut = " << fluxOut
                        << " fixedFlux = " << fixedFlux
                        << " imbalance = " << imbalance
                        << endl;
                }

                scalar massCorr = 1.0;

                if (mag(imbalance) > SMALL)
                {
                    // Scaling required: scale to match the smaller of two
                    // fluxes
                    if (fluxIn > fluxOut)
                    {
                        // Scale down incoming flux
                        // Note change of sign: imbalance is negative
                        massCorr = 1 - imbalance/(fluxIn + SMALL);

                        if (fvMesh::debug)
                        {
                            Info<< "Scaling down incoming flux with factor = "
                                << massCorr << endl;
                        }

                        scalar newFluxIn = 0;

                        // Visit all incoming flux faces and re-scale the flux
                        forAll (ibFaces, faceI)
                        {
                            const label curFace = ibFaces[faceI];
                            const bool curFlip = ibFaceFlips[faceI];

                            if (mesh.isInternalFace(curFace))
                            {
                                // Take reference to current flux
                                scalar& curFlux = phiInternal[curFace];

                                if (!curFlip)
                                {
                                    // Face points out of the live cell
                                    if (curFlux < 0)
                                    {
                                        // Flux out of the live cell
                                        curFlux *= massCorr;
                                        newFluxIn -= curFlux;
                                    }
                                }
                                else
                                {
                                    // Face points into the live cell: flip it
                                    if (curFlux >= 0)
                                    {
                                        // Flux out the live cell
                                        curFlux *= massCorr;
                                        newFluxIn += curFlux;
                                    }
                                }
                            }
                        }
                    }
                    else
                    {
                        // Scale down outgoing flux
                        massCorr = 1 + imbalance/(fluxOut + SMALL);

                        if (fvMesh::debug)
                        {
                            Info<< "Scaling down outgoing flux with factor = "
                                << massCorr << endl;
                        }

                        scalar newFluxOut = 0;

                        // Visit all outgoing flux faces and re-scale the flux
                        forAll (ibFaces, faceI)
                        {
                            const label curFace = ibFaces[faceI];
                            const bool curFlip = ibFaceFlips[faceI];

                            if (mesh.isInternalFace(curFace))
                            {
                                // Take reference to current flux
                                scalar& curFlux = phiInternal[curFace];

                                if (!curFlip)
                                {
                                    // Face points out of the live cell
                                    if (curFlux >= 0)
                                    {
                                        // Flux out of the live cell
                                        curFlux *= massCorr;
                                        newFluxOut += curFlux;
                                    }
                                }
                                else
                                {
                                    // Face points into the live cell: flip it
                                    if (curFlux < 0)
                                    {
                                        // Flux out the live cell
                                        curFlux *= massCorr;
                                        newFluxOut -= curFlux;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }


    // If the mesh is moving, adjustment needs to be calculated on
    // relative fluxes.  Now reverting to absolute fluxes.  HJ, 13/Feb/2009
    if (mesh.moving())
    {
        fvc::makeAbsolute(phi, U);
    }
}


// ************************************************************************* //
