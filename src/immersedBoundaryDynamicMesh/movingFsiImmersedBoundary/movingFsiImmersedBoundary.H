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

Class
    Foam::movingFsiImmersedBoundary

Description
    Moving immersed-boundary surface handler for FSI coupling (adapted from
    movingImmersedBoundary in foam-extend 4.0).

Note
    Modified for waveFlexIbFoam by Yuan Gao, Xuchen Liu, Jing Yuan (2026).

SourceFiles
    movingFsiImmersedBoundary.C

\*---------------------------------------------------------------------------*/

#ifndef movingFsiImmersedBoundary_H
#define movingFsiImmersedBoundary_H

#include "fvMesh.H"
#include "triSurfaceMesh.H"
#include "fvPatchFields.H"
#include "immersedBoundaryFvPatchFields.H"
#include "fluidSolidIbInterface.H"
#include "autoPtr.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class movingFsiImmersedBoundary Declaration
\*---------------------------------------------------------------------------*/

class movingFsiImmersedBoundary
{
    // Private data

        //- Patch name
        const word name_;

        //- Mesh reference
        const fvMesh& mesh_;
        
        //Time& time_= const_cast<Time&>(mesh().time());
        //Time& time_;//= const_cast<Time&>(mesh().time());

        //- Overset region motion control function
        //autoPtr<solidBodyMotionFunction> sbmfPtr_;
        //fluidSolidIbInterface a;

        //- Reference tri surface mesh position
        triSurfaceMesh refIbSurface_;            


    // Private Member Functions

        //- Disallow default bitwise copy construct
        movingFsiImmersedBoundary(const movingFsiImmersedBoundary&);

        //- Disallow default bitwise assignment
        void operator=(const movingFsiImmersedBoundary&);


public:

    // Constructors
    

        //- Construct from dictionary
        movingFsiImmersedBoundary
        (
            const word& name,
            const fvMesh& mesh
            //const dictionary& dict
        );


    //- Destructor
    ~movingFsiImmersedBoundary();

    // Member Functions

        //- Return name
        const word& name() const
        {
            return name_;
        }

        //- Return mesh
        const fvMesh& mesh() const
        {
            return mesh_;
        }
	
	/*Time& time()
	{
	    return time_;
	}*/
        //- Move immersed boundary patch points
        void movePoints() const;
        
        //vectorField displs =a.ftrpointsdispls()[0];
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
