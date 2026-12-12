/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Class
    IbmCouplingInterface

Description
    Strong partitioned Dirichlet-Neumann immersed-boundary FSI coupling with
    Aitken-accelerated under-relaxation (adapted from strongCppCouplingInterface
    in solids4Foam).

Author
    Zeljko Tukovic, FSB Zagreb.  All rights reserved.
    Philip Cardiff, UCD. All rights reserved.
    Modified for waveFlexIbFoam by Yuan Gao, Xuchen Liu, Jing Yuan (2026).

SourceFiles
    IbmCouplingInterface.C

\*---------------------------------------------------------------------------*/

#ifndef IbmCouplingInterface_H
#define IbmCouplingInterface_H

#include "fluidSolidIbInterface.H"
#include "couplingHistory.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fluidSolidIbInterfaces
{

/*---------------------------------------------------------------------------*\
                        Class IbmCouplingInterface Declaration
\*---------------------------------------------------------------------------*/

class IbmCouplingInterface
:
    public fluidSolidIbInterface
{
    // Private data

        //- Fixed under-relaxation factor
        const scalar relaxationFactor_;

        //- Maximum fixed under-relaxation factor
        const scalar relaxationFactorMax_;

        //- Minimum Aitken under-relaxation factor
        const scalar relaxationFactorMin_;

        //- Predict solid
        const Switch predictSolid_;
        
        vectorField everystepftrcood_;

        //- List of Aitken under-relaxation factors
        List<scalar> aitkenRelaxationFactors_;

        //- Optional accepted-step interface histories (master only), enabled
        //  by couplingHistory { traction FILE; displacement FILE; }
        autoPtr<couplingHistoryWriter> tractionHistoryWriter_;
        autoPtr<couplingHistoryWriter> displacementHistoryWriter_;


    // Private Member Functions

        //- Disallow default bitwise copy construct
        IbmCouplingInterface(const IbmCouplingInterface&);

        //- Disallow default bitwise assignment
        void operator=(const IbmCouplingInterface&);

        //- Align the runtime immersed surface exactly with the latest solid
        //  total displacement before committing the updated-Lagrangian mesh.
        //  Returns false without moving either geometry if validation fails.
        bool synchronizeImmersedSurfaceToSolid();

        //- Solid global-patch face centres in the reference configuration
        //  (the item coordinates of the traction history)
        vectorField solidReferenceFaceCentres(const label interfaceI);


public:

    //- Runtime type information
    TypeName("Ibm");


    // Constructors

        //- Construct from components
        IbmCouplingInterface
        (
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );
	

    // Destructor

        virtual ~IbmCouplingInterface()
        {}


    // Member Functions

        // Edit

            //- Evolve the interface
            virtual bool evolve();

            //- Calculate interface displacement
            virtual void updateDisplacement();
            
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluidSolidIbInterfaces


} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
