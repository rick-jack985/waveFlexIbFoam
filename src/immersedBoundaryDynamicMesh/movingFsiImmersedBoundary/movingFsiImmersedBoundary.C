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

#include "movingFsiImmersedBoundary.H"
#include "immersedBoundaryPolyPatch.H"
#include "transformField.H"
#include "immersedBoundaryFsiFvMesh.H"
//namespace Foam
//{
// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::movingFsiImmersedBoundary::movingFsiImmersedBoundary
(
    const word& name,
    const fvMesh& mesh
    //const dictionary& dict
)
:
    //time_(const_cast<Time&>(mesh.time())),
    //a("Ibm",time(),dynamicFvMesh::defaultRegion),//fluidSolidIbInterface("Ibm",time(),dynamicFvMesh::defaultRegion),
    name_(name),
    mesh_(mesh),    
    //sbmfPtr_(solidBodyMotionFunction::New(dict, mesh.time())),
    refIbSurface_
    (
        IOobject
        (
            name  + ".ftr",
            mesh.time().constant(),      // instance
            "triSurface",                // local
            mesh,                        // registry
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::movingFsiImmersedBoundary::~movingFsiImmersedBoundary()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::movingFsiImmersedBoundary::movePoints() const
{
    // Get ibMesh from patch
    const label patchID = mesh().boundaryMesh().findPatchID(name());

    if (patchID < 0)
    {
        FatalErrorIn
        (
            "void movingFsiImmersedBoundary::movePoints() const"
        )   << "Patch " << name() << " not found.  Available patch names: "
            << mesh().boundaryMesh().names()
            << abort(FatalError);
    }

    // Get non-const reference to velocity field
    volVectorField& U = const_cast<volVectorField&>
    (
        mesh().lookupObject<volVectorField>("U")
    );

    // Get non-const reference to patch field
    immersedBoundaryFvPatchVectorField& ibPatchField =
        refCast<immersedBoundaryFvPatchVectorField>
        (
            U.boundaryField()[patchID]
        );


    const immersedBoundaryPolyPatch& cibPatch =
        refCast<const immersedBoundaryPolyPatch>
        (
            mesh().boundaryMesh()[patchID]
        );

    // Get non-const reference to patch
    immersedBoundaryPolyPatch& ibPatch =
        const_cast<immersedBoundaryPolyPatch&>(cibPatch);

    const vectorField oldIbPoints = ibPatch.ibMesh().coordinates();
    

    // Move points
    

    // Set refValue_ to moving boundary velocity
    ibPatchField.refValue() =
        (ibPatch.ibMesh().coordinates() - oldIbPoints)/
        mesh().time().deltaT().value();
}

//}


// ************************************************************************* //
