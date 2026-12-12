// Conformal reference-coordinate total-displacement residual transfer (waveFlexIbFoam).
// Copyright (C) 2026 Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University.
// Distributed under the GNU General Public License v3.0 or later.
const vectorField& solidlocalPoints1 = solidzone1.localPoints();
const vectorField& fluidlocalPoints1 = fluidNewZone.localPoints();

const scalar referencePointTolSqr1 = sqr(5e-5);

forAll(solidlocalPoints1, pointI)
{
    const point& sp = solidlocalPoints1[pointI];
    scalar minDistSqr = GREAT;
    label nearestFluidPoint = -1;

    forAll(fluidlocalPoints1, fluidPointI)
    {
        const scalar distSqr = magSqr(fluidlocalPoints1[fluidPointI] - sp);
        if (distSqr < minDistSqr)
        {
            minDistSqr = distSqr;
            nearestFluidPoint = fluidPointI;
        }
    }

    if
    (
        nearestFluidPoint < 0
     || minDistSqr > referencePointTolSqr1
    )
    {
        FatalErrorIn("Direct displacement mapping")
            << "Cannot match solid point with fluid point; nearest distance="
            << Foam::sqrt(minDistSqr)
            << abort(FatalError);
    }

    solidZonePointsTotDispl[nearestFluidPoint] =
        solidZonePointsTotDisplsAtSolid[pointI];
}
