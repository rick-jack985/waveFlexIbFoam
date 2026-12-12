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

Note
    Modified for waveFlexIbFoam by Yuan Gao, Xuchen Liu, Jing Yuan (2026).

\*---------------------------------------------------------------------------*/

#include "ggiInterfaceToInterfaceIbMapping.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace interfaceToInterfaceIbMappings
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(ggiInterfaceToInterfaceIbMapping, 0);
addToRunTimeSelectionTable
(
    interfaceToInterfaceIbMapping, ggiInterfaceToInterfaceIbMapping, dictionary
);


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

#ifdef FOAMEXTEND
void ggiInterfaceToInterfaceIbMapping::makeInterpolator() const
{
    if (interpolatorPtr_.valid())
    {
        FatalErrorIn
        (
            "void ggiInterfaceToInterfaceIbMapping::makeInterpolator() const"
        )   << "Pointer is already set!"
            << abort(FatalError);
    }

    Info<< "Create GGI zone-to-zone interpolator" << endl;

    interpolatorPtr_.set
    (
        new GGIInterpolation<standAlonePatch, standAlonePatch>
        (
            zoneA(),
            zoneB(),
            tensorField(0),
            tensorField(0),
            vectorField(0), // Slave-to-master separation. Bug fix
            true,           // Patch data is complete on all processors
            SMALL,          // Non-overlapping face tolerances
            SMALL,
            true,           // Rescale weighting factors
            ggiInterpolation::BB_OCTREE
        )
    );

    //checkZoneAToZoneBError();
    //checkZoneBToZoneAError();

    /*Info<< "Number of uncovered master faces: "
        << interpolatorPtr_().uncoveredMasterFaces().size() << nl
        << "Number of uncovered slave faces: "
        << interpolatorPtr_().uncoveredSlaveFaces().size() << nl << endl;*/
}

const GGIInterpolation<standAlonePatch, standAlonePatch>&
ggiInterfaceToInterfaceIbMapping::interpolator() const
{
    if (interpolatorPtr_.empty())
    {
        makeInterpolator();
    }

    return interpolatorPtr_();
}


#endif

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

ggiInterfaceToInterfaceIbMapping::ggiInterfaceToInterfaceIbMapping
(
    const word& type,
    const dictionary& dict,
    const primitivePatch& patchA,
    const primitivePatch& patchB,
    //const globalPolyPatch& globalPatchA,
    const standAlonePatch& globalPatchA,
    const globalPolyPatch& globalPatchB
)
:
    interfaceToInterfaceIbMapping
    (
        type, dict, patchA, patchB, globalPatchA, globalPatchB
    )
#ifdef FOAMEXTEND
    ,
    interpolatorPtr_()
#endif
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void ggiInterfaceToInterfaceIbMapping::transferFacesZoneToZone
(
    const standAlonePatch& fromZone, // from zone
    const standAlonePatch& toZone,   // to zone
    const Field<scalar>& fromField,  // from field
    Field<scalar>& toField           // to field
) const
{
#ifdef FOAMEXTEND
    transferFacesZoneToZone<scalar>(fromZone, toZone, fromField, toField);
#else
    notImplemented("Not implemented for this version of OpenFOAM/FOAM");
#endif
}


void ggiInterfaceToInterfaceIbMapping::transferPointsZoneToZone
(
    const standAlonePatch& fromZone, // from zone
    const standAlonePatch& toZone,   // to zone
    const Field<scalar>& fromField,  // from field
    Field<scalar>& toField           // to field
) const
{
#ifdef FOAMEXTEND
    transferPointsZoneToZone<scalar>(fromZone, toZone, fromField, toField);
#else
    notImplemented("Not implemented for this version of OpenFOAM/FOAM");
#endif
}


void ggiInterfaceToInterfaceIbMapping::transferFacesZoneToZone
(
    const standAlonePatch& fromZone, // from zone
    const standAlonePatch& toZone,   // to zone
    const Field<vector>& fromField,  // from field
    Field<vector>& toField           // to field
) const
{
#ifdef FOAMEXTEND
    transferFacesZoneToZone<vector>(fromZone, toZone, fromField, toField);
#else
    notImplemented("Not implemented for this version of OpenFOAM/FOAM");
#endif
}


void ggiInterfaceToInterfaceIbMapping::transferPointsZoneToZone
(
    const standAlonePatch& fromZone, // from zone
    const standAlonePatch& toZone,   // to zone
    const Field<vector>& fromField,  // from field
    Field<vector>& toField           // to field
) const
{
#ifdef FOAMEXTEND
    transferPointsZoneToZone<vector>(fromZone, toZone, fromField, toField);
#else
    notImplemented("Not implemented for this version of OpenFOAM/FOAM");
#endif
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfaceToInterfaceMappings

} // End namespace Foam

// ************************************************************************* //
