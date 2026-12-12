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

#include "twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField.H"
#include "twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField.H"
#include "RASModel.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace incompressible
{
namespace RASModels
{

// Pure-phase classification tolerance switch (-Tolerances immersedBoundaryPhaseAlphaTolerance=...).
static const Foam::debug::tolerancesSwitch phaseAlphaTolerance_
(
    "immersedBoundaryPhaseAlphaTolerance",
    0.05
);

namespace
{
    // Donor belongs to the selected phase (1 water, 0 air)
    inline bool donorInPhase
    (
        const scalar alpha0,
        const label code,
        const scalar alphaTol
    )
    {
        const scalar a = max(min(alpha0, scalar(1)), scalar(0));
        return code == 1 ? a >= 1 - alphaTol : a <= alphaTol;
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField::
twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    immersedBoundaryWallFunctionFvPatchScalarField(p, iF),
    UName_("U"),
    kName_("k"),
    GName_("RASModel::G"),
    nuName_("nu"),
    nutName_("nut"),
    Cmu_(0.09),
    kappa_(0.41),
    E_(9.8),
    beta1_(0.075)
{}


twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField::
twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    immersedBoundaryWallFunctionFvPatchScalarField(p, iF, dict),
    UName_(dict.lookupOrDefault<word>("U", "U")),
    kName_(dict.lookupOrDefault<word>("k", "k")),
    GName_(dict.lookupOrDefault<word>("G", "RASModel::G")),
    nuName_(dict.lookupOrDefault<word>("nu", "nu")),
    nutName_(dict.lookupOrDefault<word>("nut", "nut")),
    Cmu_(dict.lookupOrDefault<scalar>("Cmu", 0.09)),
    kappa_(dict.lookupOrDefault<scalar>("kappa", 0.41)),
    E_(dict.lookupOrDefault<scalar>("E", 9.8)),
    beta1_(dict.lookupOrDefault<scalar>("beta1", 0.075))
{}


twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField::
twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField
(
    const twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    immersedBoundaryWallFunctionFvPatchScalarField(ptf, p, iF, mapper),
    UName_(ptf.UName_),
    kName_(ptf.kName_),
    GName_(ptf.GName_),
    nuName_(ptf.nuName_),
    nutName_(ptf.nutName_),
    Cmu_(ptf.Cmu_),
    kappa_(ptf.kappa_),
    E_(ptf.E_),
    beta1_(ptf.beta1_)
{}


twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField::
twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField
(
    const twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField& owfpsf
)
:
    immersedBoundaryWallFunctionFvPatchScalarField(owfpsf),
    UName_(owfpsf.UName_),
    kName_(owfpsf.kName_),
    GName_(owfpsf.GName_),
    nuName_(owfpsf.nuName_),
    nutName_(owfpsf.nutName_),
    Cmu_(owfpsf.Cmu_),
    kappa_(owfpsf.kappa_),
    E_(owfpsf.E_),
    beta1_(owfpsf.beta1_)
{}


twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField::
twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField
(
    const twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField& owfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    immersedBoundaryWallFunctionFvPatchScalarField(owfpsf, iF),
    UName_(owfpsf.UName_),
    kName_(owfpsf.kName_),
    GName_(owfpsf.GName_),
    nuName_(owfpsf.nuName_),
    nutName_(owfpsf.nutName_),
    Cmu_(owfpsf.Cmu_),
    kappa_(owfpsf.kappa_),
    E_(owfpsf.E_),
    beta1_(owfpsf.beta1_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// Evaluate moving-wall two-phase omega, production, turbulent viscosity, and
// tangential wall-shear quantities using phase-separated near-wall sampling.
void twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    // If G field is not present, execute zero gradient evaluation
    // HJ, 20/Mar/2011
    if (!db().foundObject<volScalarField>(GName_))
    {
        InfoIn
        (
            "void twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField::"
            "updateCoeffs()"
        )   << "Cannot access " << GName_ << " field.  for patch "
            << patch().name() << ".  Evaluating as regular immersed boundary"
            << endl;

        immersedBoundaryFvPatchScalarField::updateCoeffs();

        return;
    }

    const vectorField& n = ibPatch().ibNormals();

    const RASModel& rasModel = db().lookupObject<RASModel>("RASProperties");
    const scalar yPlusLam = rasModel.yPlusLam(kappa_, E_);
    const scalar kFloor = rasModel.k0().value();
    const scalar omegaFloor = rasModel.omega0().value();

    const scalar Cmu25 = pow(Cmu_, 0.25);
    const scalar Cmu50 = sqrt(Cmu_);

    volScalarField& G = const_cast<volScalarField&>
        (db().lookupObject<volScalarField>(GName_));

    // Grab values of other fields required for wall functions

    // Velocity
    const fvPatchVectorField& Uwg =
      patch().lookupPatchField<volVectorField, vector>(UName_);
    const twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField& Uw =
        refCast<const twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField>
        (
            Uwg
        );

    // Calculate tangential component, taking into account wall velocity
    vectorField UtanOld =
        (I - sqr(n)) & (Uw.ibSamplingPointValue() - Uw.ibValue());
    scalarField magUtanOld = mag(UtanOld);

    // Tangential velocity component
    scalarField& UTangentialNew = Uw.wallTangentialValue();

    // Wall shear stress
    vectorField& tauWall = Uw.tauWall();

    // Turbulence kinetic energy
    const fvPatchScalarField& kg =
        patch().lookupPatchField<volScalarField, scalar>(kName_);
    const immersedBoundaryWallFunctionFvPatchScalarField& kw =
        refCast<const immersedBoundaryWallFunctionFvPatchScalarField>(kg);

    // Current and new values of k at sampling point
    scalarField k = kw.ibSamplingPointValue();
    scalarField& kNew = kw.wallValue();

    // Turbulent viscosity
    const fvPatchScalarField& nutwg =
       patch().lookupPatchField<volScalarField, scalar>(nutName_);
    const immersedBoundaryWallFunctionFvPatchScalarField& nutw =
        refCast<const immersedBoundaryWallFunctionFvPatchScalarField>(nutwg);

    // New values of nut
    scalarField& nutNew = nutw.wallValue();

    const scalarField magGradUw = mag(Uw.ibGrad());

    // Get the IB addressing and distance
    const labelList& ibc = ibPatch().ibCells();
    const volScalarField& nuField =
        db().lookupObject<volScalarField>(nuName_);
    scalarField nu(ibc.size(), scalar(0));
    forAll(ibc, ibCellI)
    {
        nu[ibCellI] = max(nuField.internalField()[ibc[ibCellI]], VSMALL);
        k[ibCellI] = max(k[ibCellI], kFloor);
    }

    // Sample same-phase donors when the stencil crosses the free surface.
    labelList phaseCode(ibc.size(), -1);
    scalarField phaseWeightSum(ibc.size(), scalar(1));
    const bool phaseSeparation =
        db().foundObject<volScalarField>("alpha1");
    const scalar alphaTol = min
    (
        max(scalar(phaseAlphaTolerance_()), scalar(SMALL)),
        scalar(0.49)
    );
    const scalar alphaWater = 1 - alphaTol;
    autoPtr<FieldField<Field, scalar> > procAlphaPtr;
    if (phaseSeparation)
    {
        const scalarField& alphaI =
            db().lookupObject<volScalarField>("alpha1").internalField();
        const volVectorField& UField =
            db().lookupObject<volVectorField>(UName_);
        const vectorField& UI = UField.internalField();
        const scalarField& kI =
            db().lookupObject<volScalarField>(kName_).internalField();
        const scalarField& nuI = nuField.internalField();

        // Collective: every processor takes part even without IB cells
        procAlphaPtr.reset
        (
            new FieldField<Field, scalar>(ibPatch().sendAndReceive(alphaI))
        );
        const FieldField<Field, scalar>& procAlpha = procAlphaPtr();
        const FieldField<Field, vector> procU(ibPatch().sendAndReceive(UI));
        const FieldField<Field, scalar> procK(ibPatch().sendAndReceive(kI));
        const FieldField<Field, scalar> procNu(ibPatch().sendAndReceive(nuI));

        const vectorField wallU(Uw.ibValue());

        label nSeparated = 0, nWater = 0, nAir = 0;
        label nOnePhaseFallback = 0, nMixedFallback = 0;

        forAll(ibc, ibCellI)
        {
            const labelList& donors = ibPatch().ibCellCells()[ibCellI];
            const scalarList& weights =
                ibPatch().ibSamplingWeights()[ibCellI];
            const List<labelPair>& remote =
                ibPatch().ibCellProcCells()[ibCellI];
            const scalarList& remoteWeights =
                ibPatch().ibSamplingProcWeights()[ibCellI];

            scalar wAll = 0, wAlpha = 0, wWater = 0, wAir = 0;
            vector uWater = vector::zero, uAir = vector::zero;
            scalar kWater = 0, kAir = 0, nuWater = 0, nuAir = 0;
            bool mixed = false;

            auto addDonor = [&]
            (
                const scalar w, const scalar a0,
                const vector& u, const scalar kk, const scalar nn
            )
            {
                if (w <= 0) return;
                const scalar a = max(min(a0, scalar(1)), scalar(0));
                wAll += w;
                wAlpha += w*a;
                if (a >= alphaWater)
                {
                    wWater += w; uWater += w*u; kWater += w*kk; nuWater += w*nn;
                }
                else if (a <= alphaTol)
                {
                    wAir += w; uAir += w*u; kAir += w*kk; nuAir += w*nn;
                }
                else
                {
                    mixed = true;
                }
            };

            forAll(donors, j)
            {
                const label c = donors[j];
                addDonor(weights[j], alphaI[c], UI[c], kI[c], nuI[c]);
            }
            forAll(remote, j)
            {
                const label pI = remote[j].first();
                const label cI = remote[j].second();
                addDonor
                (
                    remoteWeights[j], procAlpha[pI][cI],
                    procU[pI][cI], procK[pI][cI], procNu[pI][cI]
                );
            }

            const bool spansInterface =
                mixed || (wWater > SMALL && wAir > SMALL);
            if (wAll <= SMALL || !spansInterface)
            {
                continue;
            }

            nSeparated++;
            const scalar targetAlpha = wAlpha/wAll;
            label code = -1;
            if (targetAlpha >= 0.5 && wWater > SMALL) code = 1;
            else if (targetAlpha < 0.5 && wAir > SMALL) code = 0;
            else if (wWater > SMALL) { code = 1; nOnePhaseFallback++; }
            else if (wAir > SMALL) { code = 0; nOnePhaseFallback++; }
            else { nMixedFallback++; }

            if (code < 0)
            {
                continue;
            }

            const scalar wSel = code == 1 ? wWater : wAir;
            const vector uSel = (code == 1 ? uWater : uAir)/wSel;
            const scalar kSel = (code == 1 ? kWater : kAir)/wSel;
            const scalar nuSel = (code == 1 ? nuWater : nuAir)/wSel;
            if (code == 1) nWater++; else nAir++;

            phaseCode[ibCellI] = code;
            phaseWeightSum[ibCellI] = wSel;
            UtanOld[ibCellI] =
                (I - sqr(n[ibCellI])) & (uSel - wallU[ibCellI]);
            magUtanOld[ibCellI] = mag(UtanOld[ibCellI]);
            k[ibCellI] = max(kSel, kFloor);
            nu[ibCellI] = max(nuSel, VSMALL);
        }

        reduce(nSeparated, sumOp<label>());
        reduce(nWater, sumOp<label>());
        reduce(nAir, sumOp<label>());
        reduce(nOnePhaseFallback, sumOp<label>());
        reduce(nMixedFallback, sumOp<label>());
        label nIb = ibc.size();
        reduce(nIb, sumOp<label>());
        if (nSeparated > 0 || db().time().outputTime())
        {
            Info<< "OMEGA_PHASE_SEPARATED_SAMPLING time="
                << db().time().value() << " patch=" << patch().name()
                << " ibCells=" << nIb << " separated=" << nSeparated
                << " water=" << nWater << " air=" << nAir
                << " onePhaseFallbacks=" << nOnePhaseFallback
                << " mixedFallbacks=" << nMixedFallback
                << " alphaTol=" << alphaTol << endl;
        }
    }
    // ---- end phase-separated sampling -------------------------------------

    // Distance to sampling point
    const scalarField& ySample = ibPatch().ibSamplingPointDelta();

    // Distance from wall to IB point
    const scalarField& y = ibPatch().ibDelta();

    // Omega: store IB cell values for direct insertion
    scalarField omegaSample = this->ibSamplingPointValue();
    omegaSample = max(omegaSample, omegaFloor);

    scalarField& omegaNew = this->wallValue();

    // Mark values to be fixed
    boolList wf(ibc.size(), false);

    // Calculate wall function conditions
    forAll (ibc, ibCellI)
    {
        // Calculate yPlus from k and laminar viscosity for the IB point
        const scalar ySampleCell = max(ySample[ibCellI], VSMALL);
        const scalar yIbCell = max(y[ibCellI], VSMALL);

        scalar tauW, uTau;  // wall-shear and friction velocity from LOW

        // Friction velocity from the sampled tangential velocity (log law
        // solved for y+, as nutUWallFunction) instead of from sampled k.
        // The k-based form feeds spurious near-wall k back into tauW and G
        // (runaway k/nut and down-wall jet at the waterline).
        {
            const scalar kappaRe =
                kappa_*magUtanOld[ibCellI]*ySampleCell/nu[ibCellI];
            scalar yp = yPlusLam;
            scalar ypLast = 0;
            label iter = 0;
            do
            {
                ypLast = yp;
                yp = (kappaRe + yp)/(1.0 + log(E_*yp));
            } while (mag(yp - ypLast) > 0.01*yPlusLam && ++iter < 10);
            yp = max(yp, scalar(0));

            if (yp > yPlusLam)
            {
                uTau = yp*nu[ibCellI]/ySampleCell;
            }
            else
            {
                // Sampling point is in laminar sublayer
                uTau = sqrt(magUtanOld[ibCellI]*nu[ibCellI]/ySampleCell);
            }
            tauW = sqr(uTau);
        }

        tauWall[ibCellI] = tauW*UtanOld[ibCellI]/(magUtanOld[ibCellI] + SMALL);

        // Calculate yPlus for IB point

        const scalar yPlusIB = uTau*yIbCell/nu[ibCellI];

        // Calculate wall function data in the immersed boundary point
        if (yPlusIB > yPlusLam)
        {
            const scalar nuLam = nu[ibCellI];
            // Logarithmic region
            wf[ibCellI] = true;

            // turbulent viscosity at IB cell and at wall
            scalar nutw = max
            (
                nuLam*(yPlusIB*kappa_/log(E_*yPlusIB) - 1),
                scalar(0)
            );

            // Fix generation even though it if is not used
            G[ibc[ibCellI]] =
                (nutw + nuLam)*magGradUw[ibCellI]*uTau/(kappa_*yIbCell);

            // Compute k at the IB cell
            kNew[ibCellI] = max(tauW/Cmu50, kFloor);
            // kNew[ibCellI] = k[ibCellI];  // zero-Gradient (less stable)

            // Compute omega at the IB cell
            omegaNew[ibCellI] = max
            (
                sqrt(kNew[ibCellI])/(Cmu25*kappa_*yIbCell),
                omegaFloor
            );

            // Log-Law for tangential velocity  - uTau = Cmu25*sqrt(kNew)
            UTangentialNew[ibCellI] = uTau/kappa_*log(E_*yPlusIB);

            // Calculate turbulent viscosity
            nutNew[ibCellI] = nutw;
        }
        else
        {
            // Laminar sub-layer
            wf[ibCellI] = false;

            // G is zero  - immaterial!
            // G[ibc[ibCellI]] = 0;

            // quadratic fit
            kNew[ibCellI] = max(k[ibCellI], kFloor);

            // Compute omega at the IB cell
            omegaNew[ibCellI] = max
            (
                6.0*nu[ibCellI]/(beta1_*sqr(yIbCell)),
                omegaFloor
            );

            // Laminar sub-layer for tangential velocity: uPlus = yPlus
            UTangentialNew[ibCellI] = uTau*yPlusIB;

            // Turbulent viscosity is zero
            nutNew[ibCellI] = SMALL;
        }
    }

    // Set the fields to calculated wall function values
    Uw.wallMask() = true;
    kw.wallMask() = wf;
    nutw.wallMask() = true;
    this->wallMask() = true;

    // Insert omega values into the internal field.
    immersedBoundaryWallFunctionFvPatchScalarField::updateCoeffs();
}


void twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField::evaluate
(
    const Pstream::commsTypes commsType
)
{
    // Insert omega values into the internal field.
    this->setIbCellValues(this->wallValue());

    fvPatchScalarField::evaluate(commsType);
}


void twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField::
write(Ostream& os) const
{
    immersedBoundaryWallFunctionFvPatchScalarField::write(os);
    writeEntryIfDifferent<word>(os, "U", "U", UName_);
    writeEntryIfDifferent<word>(os, "k", "k", kName_);
    writeEntryIfDifferent<word>(os, "G", "RASModel::G", GName_);
    writeEntryIfDifferent<word>(os, "nu", "nu", nuName_);
    writeEntryIfDifferent<word>(os, "nut", "nut", nutName_);
    os.writeKeyword("Cmu") << Cmu_ << token::END_STATEMENT << nl;
    os.writeKeyword("kappa") << kappa_ << token::END_STATEMENT << nl;
    os.writeKeyword("E") << E_ << token::END_STATEMENT << nl;
    os.writeKeyword("beta1") << beta1_ << token::END_STATEMENT << nl;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    twoPhaseImmersedBoundaryOmegaPhaseSeparatedUWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace RASModels
} // End namespace incompressible
} // End namespace Foam

// ************************************************************************* //
