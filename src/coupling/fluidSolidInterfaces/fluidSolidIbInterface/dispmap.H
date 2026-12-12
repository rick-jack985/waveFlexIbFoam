// Conformal reference-coordinate point-displacement transfer (waveFlexIbFoam).
// Copyright (C) 2026 Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University.
// Distributed under the GNU General Public License v3.0 or later.
const vectorField& solidlocalPoints = solidzone1.localPoints();
const vectorField& fluidlocalPoints = fluidNewZone.localPoints();

const scalar referencePointTolSqr = sqr(5e-5);

forAll(solidlocalPoints, pointI)
{
    const point& sp = solidlocalPoints[pointI];
    scalar minDistSqr = GREAT;
    label nearestFluidPoint = -1;

    forAll(fluidlocalPoints, fluidPointI)
    {
        const scalar distSqr = magSqr(fluidlocalPoints[fluidPointI] - sp);
        if (distSqr < minDistSqr)
        {
            minDistSqr = distSqr;
            nearestFluidPoint = fluidPointI;
        }
    }

    if
    (
        nearestFluidPoint < 0
     || minDistSqr > referencePointTolSqr
    )
    {
        FatalErrorIn("Direct displacement mapping")
            << "Cannot match solid point with fluid point; nearest distance="
            << Foam::sqrt(minDistSqr)
            << abort(FatalError);
    }

    fluidZonePointsDispls[nearestFluidPoint] =
        solidZonePointsDisplsAtSolid[pointI];
}
