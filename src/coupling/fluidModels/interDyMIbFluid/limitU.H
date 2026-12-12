// Velocity magnitude limiter adapted from foam-extend 4.0 for
// waveFlexIbFoam by Yuan Gao, Xuchen Liu, Jing Yuan (2026).
// Distributed under the GNU General Public License v3.0 or later.

{
    const scalar limitMagU = pimple.dict().lookupOrDefault<scalar>("limitMagU", GREAT);

    volScalarField magU(mag(U()));

    scalar maxMagU = max(magU).value();

    const scalar maxLiveMagU = max(cellIbMask*magU).value();
    const scalar maxInactiveMagU =
        max((scalar(1) - cellIbMask)*magU).value();

    Info<< "mag(U): max: " << maxMagU
        << " live: " << maxLiveMagU
        << " inactive: " << maxInactiveMagU
        << " avg: " << magU.weightedAverage(mesh.V()).value();

    if (!Pstream::parRun() && !magU.internalField().empty())
    {
        const label maxCellI = findMax(magU.internalField());
        Info<< " maxCell=" << maxCellI
            << " C=" << mesh.C()[maxCellI]
            << " alpha=" << alpha1_[maxCellI]
            << " rho=" << rho_[maxCellI]
            << " mask=" << cellIbMask[maxCellI];
    }

    if (maxMagU > limitMagU)
    {
        U().internalField() *=
            neg(magU.internalField() - limitMagU)
          + pos(magU.internalField() - limitMagU)*
            limitMagU/(magU.internalField() + SMALL);
        U().correctBoundaryConditions();
        Info << " ...limiting" << endl;
    }
    else
    {
        Info << endl;
    }
}
