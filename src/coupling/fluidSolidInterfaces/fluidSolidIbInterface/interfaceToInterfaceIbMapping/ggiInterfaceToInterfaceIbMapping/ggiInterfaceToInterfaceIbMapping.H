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
    ggiInterfaceToInterfaceIbMapping

Description
    interfaceToInterfaceMapping wrapper for GGI interpolation

Author
    Philip Cardiff, UCD. All rights reserved.
    Modified for waveFlexIbFoam by Yuan Gao, Xuchen Liu, Jing Yuan (2026).

SourceFiles
    ggiInterfaceToInterfaceIbMapping.C

\*---------------------------------------------------------------------------*/

#ifndef ggiInterfaceToInterfaceIbMapping_H
#define ggiInterfaceToInterfaceIbMapping_H

#include "interfaceToInterfaceIbMapping.H"
#ifdef FOAMEXTEND
    #include "ggiInterpolation.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace interfaceToInterfaceIbMappings
{

/*---------------------------------------------------------------------------*\
                        Class ggiInterfaceToInterfaceIbMapping Declaration
\*---------------------------------------------------------------------------*/

class ggiInterfaceToInterfaceIbMapping
:
    public interfaceToInterfaceIbMapping
{
    // Private data

#ifdef FOAMEXTEND
        //- GGI interpolator between two standAlone patches
        mutable autoPtr< GGIInterpolation<standAlonePatch, standAlonePatch> >
            interpolatorPtr_;

    // Private Member Functions

        //- Make the GGI interpolator
        void makeInterpolator() const;

        //- Return a const access to the GGI interpolator
        const GGIInterpolation<standAlonePatch, standAlonePatch>&
            interpolator() const;

        //- Check zoneA to zoneB face interpolation error
        //void checkZoneAToZoneBError() const;

        //- Check zoneB to zoneA point interpolation error
        //void checkZoneBToZoneAError() const;

        //- Transfer/map/interpolate from one zone faces to another zone
        //  faces for Type
        template<class Type>
        void transferFacesZoneToZone
        (
            const standAlonePatch& fromZone,    // from zone
            const standAlonePatch& toZone,      // to zone
            const Field<Type>& fromField,       // from field
            Field<Type>& toField               // to field
        ) const;

        //- Transfer/map/interpolate from one zone points to another zone
        //  points for Type
        template<class Type>
        void transferPointsZoneToZone
        (
            const standAlonePatch& fromZone,    // from zone
            const standAlonePatch& toZone,      // to zone
            const Field<Type>& fromField,       // from field
            Field<Type>& toField               // to field
        ) const;
#endif

        //- Disallow default bitwise copy construct
        ggiInterfaceToInterfaceIbMapping(const ggiInterfaceToInterfaceIbMapping&);

        //- Disallow default bitwise assignment
        void operator=(const ggiInterfaceToInterfaceIbMapping&);


public:

    //- Runtime type information
    TypeName("GGI");


    // Constructors

        //- Construct from components
        ggiInterfaceToInterfaceIbMapping
        (
            const word& type,
            const dictionary& dict,
            const primitivePatch& patchA,
            const primitivePatch& patchB,
            //const globalPolyPatch& globalPatchA,
            const standAlonePatch& globalPatchA,
            const globalPolyPatch& globalPatchB
        );


    // Destructor

        virtual ~ggiInterfaceToInterfaceIbMapping()
        {}


    // Member Functions

        // Edit

            //- Transfer/map/interpolate from one zone faces to another zone
            //  faces for scalars
            virtual void transferFacesZoneToZone
            (
                const standAlonePatch& fromZone,    // from zone
                const standAlonePatch& toZone,      // to zone
                const Field<scalar>& fromField,     // from field
                Field<scalar>& toField              // to field
            ) const;

            //- Transfer/map/interpolate from one zone points to another zone
            //  points for scalars
            virtual void transferPointsZoneToZone
            (
                const standAlonePatch& fromZone,    // from zone
                const standAlonePatch& toZone,      // to zone
                const Field<scalar>& fromField,     // from field
                Field<scalar>& toField              // to field
            ) const;

            //- Transfer/map/interpolate from one zone faces to another zone
            //  faces for vectors
            virtual void transferFacesZoneToZone
            (
                const standAlonePatch& fromZone,      // from zone
                const standAlonePatch& toZone,        // to zone
                const Field<vector>& fromField,       // from field
                Field<vector>& toField                // to field
            ) const;

            //- Transfer/map/interpolate from one zone points to another zone
            //  points for vectors
            virtual void transferPointsZoneToZone
            (
                const standAlonePatch& fromZone,      // from zone
                const standAlonePatch& toZone,        // to zone
                const Field<vector>& fromField,       // from field
                Field<vector>& toField                // to field
            ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfaceToInterfaceMappings


} // End namespace Foam

#ifdef FOAMEXTEND
#ifdef NoRepository
#   include "ggiInterfaceToInterfaceIbMappingTemplates.C"
#endif
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
