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

#include "immersedBoundaryFvPatchField.H"
#include "fvPatchFieldMapper.H"
#include "fvMatrix.H"
#include "surfaceWriter.H"
#include "volFields.H"
#include "uniformDimensionedFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace
{

// Only scalar alpha1 fields are bounded.  Keeping this as a type-specialised
// helper lets the generic patch-field template remain valid for vector and
// tensor Neumann fields as well.
template<class Type>
inline Type boundGenericAlphaValue(const Type& value)
{
    return value;
}


template<>
inline scalar boundGenericAlphaValue<scalar>(const scalar& value)
{
    return min(max(value, scalar(0)), scalar(1));
}


template<class Type>
inline bool isScalarPatchFieldType()
{
    return false;
}


template<>
inline bool isScalarPatchFieldType<scalar>()
{
    return true;
}


template<class Type>
inline void assignScalarFieldToGenericField
(
    Field<Type>&,
    const scalarField&
)
{}


template<>
inline void assignScalarFieldToGenericField<scalar>
(
    Field<scalar>& target,
    const scalarField& source
)
{
    target = source;
}

}

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

template<class Type>
const Foam::debug::optimisationSwitch
immersedBoundaryFvPatchField<Type>::nBcIter_
(
    "immersedBoundaryNBCIter",
    5
);


template<class Type>
const Foam::debug::tolerancesSwitch
immersedBoundaryFvPatchField<Type>::bcTolerance_
(
    "immersedBoundaryBCTolerance",
    0.01
);


template<class Type>
const Foam::debug::tolerancesSwitch
immersedBoundaryFvPatchField<Type>::phaseAirAlphaMax_
(
    "immersedBoundaryAirAlphaMax",
    0.05
);


template<class Type>
const Foam::debug::tolerancesSwitch
immersedBoundaryFvPatchField<Type>::phaseWaterAlphaMin_
(
    "immersedBoundaryWaterAlphaMin",
    0.95
);


template<class Type>
const Foam::debug::tolerancesSwitch
immersedBoundaryFvPatchField<Type>::phaseBoundFactor_
(
    "immersedBoundaryPhaseBoundFactor",
    2
);


template<class Type>
const Foam::debug::optimisationSwitch
immersedBoundaryFvPatchField<Type>::phaseSeparatedReport_
(
    "immersedBoundaryPhaseSeparatedReport",
    0
);


template<class Type>
const Foam::debug::tolerancesSwitch
immersedBoundaryFvPatchField<Type>::pressureDiagRegularisation_
(
    "immersedBoundaryPressureDiagonalRegularisation",
    0.0
);


template<class Type>
const Foam::debug::tolerancesSwitch
immersedBoundaryFvPatchField<Type>::pressurePivotFloor_
(
    "immersedBoundaryPressurePivotFloor",
    1e-14
);


template<class Type>
const Foam::debug::optimisationSwitch
immersedBoundaryFvPatchField<Type>::pressureMatrixReport_
(
    "immersedBoundaryPressureMatrixReport",
    0
);


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class Type>
void immersedBoundaryFvPatchField<Type>::updateIbValues() const
{
    // Create IB cell values first
    Field<Type> ibcv
    (
        this->internalField(),
        ibPatch_.ibCells()
    );

    if (this->fixesValue())
    {
        ibValue_ = ibPatch_.toIbPoints(refValue_);
        ibGrad_ = (ibValue_ - ibcv)/ibPatch_.ibDelta();

        // Reverse normals for external flow
        if (!ibPatch_.internalFlow())
        {
            ibGrad_ *= -1;
        }
    }
    else
    {
        ibGrad_ = ibPatch_.toIbPoints(refGrad_);

        if
        (
            isScalarPatchFieldType<Type>()
         && this->dimensionedInternalField().name() == "p"
         && mesh_.foundObject<volScalarField>("pd")
         && mesh_.foundObject<uniformDimensionedVectorField>("g")
        )
        {
            const volScalarField& pd =
                mesh_.lookupObject<volScalarField>("pd");
            const vector gVec =
                mesh_.lookupObject<uniformDimensionedVectorField>("g").value();
            const labelList& ibc = ibPatch_.ibCells();
            const vectorField& ibp = ibPatch_.ibPoints();
            const label patchI = this->patch().index();

            scalarField pSurf(ibc.size(), 0.0);
            if
            (
                isA<immersedBoundaryFvPatchField<scalar> >
                (
                    pd.boundaryField()[patchI]
                )
            )
            {
                const immersedBoundaryFvPatchField<scalar>& pdPatch =
                    refCast<const immersedBoundaryFvPatchField<scalar> >
                    (
                        pd.boundaryField()[patchI]
                    );
                const scalarField& pdSurf = pdPatch.ibValue();
                const scalarField& rhoSurf = pdPatch.ibSurfaceDensity();

                if
                (
                    pdSurf.size() == ibc.size()
                 && rhoSurf.size() == ibc.size()
                )
                {
                    pSurf = pdSurf + rhoSurf*(gVec & ibp);
                }
                else if (mesh_.foundObject<volScalarField>("rho"))
                {
                    const scalarField& pdI = pd.internalField();
                    const scalarField& rhoI =
                        mesh_.lookupObject<volScalarField>("rho")
                            .internalField();
                    forAll (ibc, cellI)
                    {
                        const label curCell = ibc[cellI];
                        pSurf[cellI] =
                            pdI[curCell] + rhoI[curCell]*(gVec & ibp[cellI]);
                    }
                }
            }

            ibValue_.setSize(ibc.size());
            assignScalarFieldToGenericField(ibValue_, pSurf);
            return;
        }

        ibValue_ = ibcv + ibGrad_*ibPatch_.ibDelta();
    }
}


// Near-wall Dirichlet velocity reconstruction combining live-fluid polynomial
// least-squares in single-phase regions with phase-separated inverse-distance
// sampling when the donor stencil crosses the water-air interface.
template<class Type>
Foam::tmp<Foam::Field<Type> >
immersedBoundaryFvPatchField<Type>::
imposePhaseSeparatedVelocityCondition() const
{
    const labelList& ibc = ibPatch_.ibCells();
    const labelListList& ibCellCells = ibPatch_.ibCellCells();
    const List<List<labelPair> >& ibCellProcCells =
        ibPatch_.ibCellProcCells();
    const labelListList& stableCellCells = ibPatch_.stableLsCellCells();
    const List<List<labelPair> >& stableProcCells =
        ibPatch_.stableLsCellProcCells();
    const scalarField& stableScales = ibPatch_.stableLsScales();
    const PtrList<scalarRectangularMatrix>& stableMatrices =
        ibPatch_.stableLsDirichletMatrices();
    const labelList& stableOrders = ibPatch_.stableLsDirichletOrders();

    const vectorField& ibp = ibPatch_.ibPoints();
    const vectorField& ibn = ibPatch_.ibNormals();
    const vectorField& samplingPoints = ibPatch_.ibSamplingPoints();
    const vectorField& C = mesh_.cellCentres();
    const scalarField& gamma = ibPatch_.gamma().internalField();
    const vectorListList& procC = ibPatch_.ibProcCentres();
    const scalarListList& procGamma = ibPatch_.ibProcGamma();

    const volScalarField& alpha =
        mesh_.lookupObject<volScalarField>("alpha1");
    const scalarField& alphaI = alpha.internalField();
    const Field<Type>& psiI = this->internalField();

    const FieldField<Field, scalar> procAlpha
    (
        ibPatch_.sendAndReceive(alphaI)
    );

    const scalar alphaAir = min
    (
        max(phaseAirAlphaMax_(), scalar(SMALL)),
        scalar(0.49)
    );
    const scalar alphaWater = max
    (
        min(phaseWaterAlphaMin_(), scalar(1 - SMALL)),
        scalar(0.51)
    );
    const scalar boundFactor = max
    (
        phaseBoundFactor_(),
        scalar(1)
    );

    const Field<Type> boundaryValues =
        ibPatch_.toIbPoints(refValue_);
    ibValue_ = boundaryValues;
    ibGrad_.setSize(ibc.size());
    ibGrad_ = pTraits<Type>::zero;

    tmp<Field<Type> > tpolyPsi(new Field<Type>(psiI, ibc));
    Field<Type>& polyPsi = tpolyPsi();
    const Field<Type> fallbackAnchor(polyPsi);

    label counter = 0;
    scalarField error(ibc.size(), 0);
    scalar maxError = 0;
    label nSeparated = 0;
    label nOnePhaseFallback = 0;
    label nMixedFallback = 0;
    label nNoDonorFallback = 0;
    label nBoundedFallback = 0;
    label nQuadraticLs = 0;
    label nLinearLs = 0;

    do
    {
        counter++;

        const FieldField<Field, Type> procPsi
        (
            ibPatch_.sendAndReceive(psiI)
        );

        scalar maxMagPolyPsi = 0;
        nSeparated = 0;
        nOnePhaseFallback = 0;
        nMixedFallback = 0;
        nNoDonorFallback = 0;
        nBoundedFallback = 0;
        nQuadraticLs = 0;
        nLinearLs = 0;

        forAll (ibc, cellI)
        {
            const label curCell = ibc[cellI];
            const labelList& curCells = ibCellCells[cellI];
            const List<labelPair>& curProcCells =
                ibCellProcCells[cellI];
            const vector& samplingPoint = samplingPoints[cellI];

            Type waterSum = pTraits<Type>::zero;
            Type airSum = pTraits<Type>::zero;
            Type wetSideSum = pTraits<Type>::zero;
            Type drySideSum = pTraits<Type>::zero;
            Type allSum = pTraits<Type>::zero;
            scalar waterWeight = 0;
            scalar airWeight = 0;
            scalar wetSideWeight = 0;
            scalar drySideWeight = 0;
            scalar allWeight = 0;
            scalar phaseAlphaSum = 0;
            scalar maxDonorMagnitude = 0;
            bool hasMixedDonor = false;

            forAll (curCells, donorI)
            {
                const label donorCell = curCells[donorI];

                if (gamma[donorCell] > SMALL)
                {
                    const scalar weight = 1.0/
                    (
                        mag(C[donorCell] - samplingPoint) + SMALL
                    );
                    const scalar donorAlpha = max
                    (
                        min(alphaI[donorCell], scalar(1)),
                        scalar(0)
                    );

                    allSum += weight*psiI[donorCell];
                    allWeight += weight;
                    phaseAlphaSum += weight*donorAlpha;
                    maxDonorMagnitude = max
                    (
                        maxDonorMagnitude,
                        mag(psiI[donorCell])
                    );

                    if (donorAlpha >= 0.5)
                    {
                        wetSideSum += weight*psiI[donorCell];
                        wetSideWeight += weight;
                    }
                    else
                    {
                        drySideSum += weight*psiI[donorCell];
                        drySideWeight += weight;
                    }

                    if (donorAlpha >= alphaWater)
                    {
                        waterSum += weight*psiI[donorCell];
                        waterWeight += weight;
                    }
                    else if (donorAlpha <= alphaAir)
                    {
                        airSum += weight*psiI[donorCell];
                        airWeight += weight;
                    }
                    else
                    {
                        hasMixedDonor = true;
                    }
                }
            }

            forAll (curProcCells, donorI)
            {
                const label procI = curProcCells[donorI].first();
                const label procCellI = curProcCells[donorI].second();

                if (procGamma[procI][procCellI] > SMALL)
                {
                    const scalar weight = 1.0/
                    (
                        mag(procC[procI][procCellI] - samplingPoint)
                      + SMALL
                    );
                    const scalar donorAlpha = max
                    (
                        min(procAlpha[procI][procCellI], scalar(1)),
                        scalar(0)
                    );
                    const Type& donorValue =
                        procPsi[procI][procCellI];

                    allSum += weight*donorValue;
                    allWeight += weight;
                    phaseAlphaSum += weight*donorAlpha;
                    maxDonorMagnitude = max
                    (
                        maxDonorMagnitude,
                        mag(donorValue)
                    );

                    if (donorAlpha >= 0.5)
                    {
                        wetSideSum += weight*donorValue;
                        wetSideWeight += weight;
                    }
                    else
                    {
                        drySideSum += weight*donorValue;
                        drySideWeight += weight;
                    }

                    if (donorAlpha >= alphaWater)
                    {
                        waterSum += weight*donorValue;
                        waterWeight += weight;
                    }
                    else if (donorAlpha <= alphaAir)
                    {
                        airSum += weight*donorValue;
                        airWeight += weight;
                    }
                    else
                    {
                        hasMixedDonor = true;
                    }
                }
            }

            const bool spansInterface =
                hasMixedDonor
             || (waterWeight > SMALL && airWeight > SMALL);
            const Type oldPolyPsi = polyPsi[cellI];

            if (spansInterface)
            {
                nSeparated++;

                const scalar alphaTarget = min
                (
                    max
                    (
                        phaseAlphaSum/(allWeight + SMALL),
                        scalar(0)
                    ),
                    scalar(1)
                );
                const bool selectWater = (alphaTarget >= 0.5);

                Type separatedSampleValue = fallbackAnchor[cellI];
                if (selectWater && waterWeight > SMALL)
                {
                    separatedSampleValue = waterSum/waterWeight;
                }
                else if (!selectWater && airWeight > SMALL)
                {
                    separatedSampleValue = airSum/airWeight;
                }
                else if (selectWater && wetSideWeight > SMALL)
                {
                    separatedSampleValue = wetSideSum/wetSideWeight;
                    nOnePhaseFallback++;
                }
                else if (!selectWater && drySideWeight > SMALL)
                {
                    separatedSampleValue = drySideSum/drySideWeight;
                    nOnePhaseFallback++;
                }
                else if (allWeight > SMALL)
                {
                    separatedSampleValue = allSum/allWeight;
                    nMixedFallback++;
                }
                else
                {
                    nNoDonorFallback++;
                }

                const scalar cellDistance =
                    mag(C[curCell] - ibp[cellI]);
                const scalar samplingDistance =
                    mag(samplingPoint - ibp[cellI]);
                const scalar positionFraction = min
                (
                    max
                    (
                        cellDistance/(samplingDistance + SMALL),
                        scalar(0)
                    ),
                    scalar(1)
                );

                polyPsi[cellI] = boundaryValues[cellI]
                  + positionFraction
                   *(separatedSampleValue - boundaryValues[cellI]);

                ibGrad_[cellI] =
                    (boundaryValues[cellI] - separatedSampleValue)
                   /(samplingDistance + SMALL);

                if (!ibPatch_.internalFlow())
                {
                    ibGrad_[cellI] *= -1;
                }
            }
            else
            {
                const scalarRectangularMatrix& curInvMatrix =
                    stableMatrices[cellI];
                const label fitOrder = stableOrders[cellI];
                const labelList& fitCells = stableCellCells[cellI];
                const List<labelPair>& fitProcCells = stableProcCells[cellI];
                Field<Type> coeffs
                (
                    curInvMatrix.n(),
                    pTraits<Type>::zero
                );
                Field<Type> source
                (
                    fitCells.size() + fitProcCells.size(),
                    pTraits<Type>::zero
                );

                label pointID = 0;
                forAll (fitCells, donorI)
                {
                    source[pointID++] =
                        psiI[fitCells[donorI]] - boundaryValues[cellI];
                }

                forAll (fitProcCells, donorI)
                {
                    source[pointID++] = procPsi
                    [
                        fitProcCells[donorI].first()
                    ]
                    [
                        fitProcCells[donorI].second()
                    ] - boundaryValues[cellI];
                }

                forAll (coeffs, coeffI)
                {
                    forAll (source, sourceI)
                    {
                        coeffs[coeffI] +=
                            curInvMatrix[coeffI][sourceI]*source[sourceI];
                    }
                }

                const scalar fitScale = stableScales[cellI];
                const vector R = (C[curCell] - ibp[cellI])/fitScale;

                if (fitOrder == 2)
                {
                    nQuadraticLs++;
                    polyPsi[cellI] =
                        boundaryValues[cellI]
                      + coeffs[0]*R.x()
                      + coeffs[1]*R.y()
                      + coeffs[2]*R.x()*R.y()
                      + coeffs[3]*sqr(R.x())
                      + coeffs[4]*sqr(R.y());

                    if (mesh_.nGeometricD() == 3)
                    {
                        polyPsi[cellI] +=
                            coeffs[5]*R.z()
                          + coeffs[6]*R.x()*R.z()
                          + coeffs[7]*R.y()*R.z()
                          + coeffs[8]*sqr(R.z());
                    }

                    ibGrad_[cellI] =
                       -coeffs[0]*ibn[cellI].x()
                      - coeffs[1]*ibn[cellI].y();

                    if (mesh_.nGeometricD() == 3)
                    {
                        ibGrad_[cellI] += -coeffs[5]*ibn[cellI].z();
                    }
                    ibGrad_[cellI] /= fitScale;
                }
                else if (fitOrder == 1)
                {
                    nLinearLs++;
                    polyPsi[cellI] =
                        boundaryValues[cellI]
                      + coeffs[0]*R.x()
                      + coeffs[1]*R.y();

                    ibGrad_[cellI] =
                       -coeffs[0]*ibn[cellI].x()
                      - coeffs[1]*ibn[cellI].y();

                    if (mesh_.nGeometricD() == 3)
                    {
                        polyPsi[cellI] += coeffs[2]*R.z();
                        ibGrad_[cellI] += -coeffs[2]*ibn[cellI].z();
                    }
                    ibGrad_[cellI] /= fitScale;
                }

                const scalar samplingDistance =
                    mag(samplingPoint - ibp[cellI]);
                const scalar donorScale = max
                (
                    maxDonorMagnitude,
                    mag(boundaryValues[cellI])
                ) + SMALL;
                const scalar gradientScale =
                    donorScale/(samplingDistance + SMALL);

                if
                (
                    fitOrder == 0
                 || allWeight <= SMALL
                 || !(mag(polyPsi[cellI]) <= boundFactor*donorScale)
                 || !(mag(ibGrad_[cellI]) <= boundFactor*gradientScale)
                )
                {
                    const Type sampleValue = allWeight > SMALL
                      ? allSum/allWeight
                      : fallbackAnchor[cellI];
                    const scalar cellDistance =
                        mag(C[curCell] - ibp[cellI]);
                    const scalar positionFraction = min
                    (
                        max
                        (
                            cellDistance/(samplingDistance + SMALL),
                            scalar(0)
                        ),
                        scalar(1)
                    );

                    polyPsi[cellI] = boundaryValues[cellI]
                      + positionFraction
                       *(sampleValue - boundaryValues[cellI]);
                    ibGrad_[cellI] =
                        (boundaryValues[cellI] - sampleValue)
                       /(samplingDistance + SMALL);

                    if (!ibPatch_.internalFlow())
                    {
                        ibGrad_[cellI] *= -1;
                    }

                    if (fitOrder == 2)
                    {
                        nQuadraticLs--;
                    }
                    else if (fitOrder == 1)
                    {
                        nLinearLs--;
                    }
                    nBoundedFallback++;
                }
            }

            error[cellI] = mag(polyPsi[cellI] - oldPolyPsi);
        }

        setIbCellValues(polyPsi);

        if (!polyPsi.empty())
        {
            maxMagPolyPsi = max(mag(polyPsi));
        }

        reduce(maxMagPolyPsi, maxOp<scalar>());
        error /= maxMagPolyPsi + SMALL;

        maxError = 0;
        if (!polyPsi.empty())
        {
            maxError = max(error);
        }
        reduce(maxError, maxOp<scalar>());
    }
    while (maxError > bcTolerance_() && counter < nBcIter_());

    reduce(nSeparated, sumOp<label>());
    reduce(nOnePhaseFallback, sumOp<label>());
    reduce(nMixedFallback, sumOp<label>());
    reduce(nNoDonorFallback, sumOp<label>());
    reduce(nBoundedFallback, sumOp<label>());
    reduce(nQuadraticLs, sumOp<label>());
    reduce(nLinearLs, sumOp<label>());

    if (phaseSeparatedReport_() && Pstream::master())
    {
        InfoIn
        (
            "immersedBoundaryFvPatchField<Type>::"
            "imposePhaseSeparatedVelocityCondition() const"
        )   << this->dimensionedInternalField().name()
            << ": phase-separated IB cells = " << nSeparated
            << ", one-phase fallbacks = " << nOnePhaseFallback
            << ", mixed-cell fallbacks = " << nMixedFallback
            << ", no-donor fallbacks = " << nNoDonorFallback
            << ", bounded-LS fallbacks = " << nBoundedFallback
            << ", quadratic live-LS = " << nQuadraticLs
            << ", linear live-LS = " << nLinearLs
            << endl;
    }

    ibUpdateTimeIndex_ = ibPatch_.boundaryMesh().mesh().time().timeIndex();
    ibMotionIndex_ = ibPatch_.ibPolyPatch().motionIndex();

    return tpolyPsi;
}


// Near-wall Neumann reduced-pressure reconstruction combining live-fluid
// polynomial least-squares in single-phase regions with phase-separated
// sampling across the water-air interface.
template<class Type>
Foam::tmp<Foam::Field<Type> >
immersedBoundaryFvPatchField<Type>::
imposePhaseSeparatedPressureCondition() const
{
    const labelList& ibc = ibPatch_.ibCells();
    const labelListList& ibCellCells = ibPatch_.ibCellCells();
    const List<List<labelPair> >& ibCellProcCells =
        ibPatch_.ibCellProcCells();
    const labelListList& stableCellCells = ibPatch_.stableLsCellCells();
    const List<List<labelPair> >& stableProcCells =
        ibPatch_.stableLsCellProcCells();
    const scalarField& stableScales = ibPatch_.stableLsScales();
    const PtrList<scalarRectangularMatrix>& stableMatrices =
        ibPatch_.stableLsNeumannMatrices();
    const labelList& stableOrders = ibPatch_.stableLsNeumannOrders();

    const vectorField& ibp = ibPatch_.ibPoints();
    const vectorField& samplingPoints = ibPatch_.ibSamplingPoints();
    const vectorField& C = mesh_.cellCentres();
    const scalarField& gamma = ibPatch_.gamma().internalField();
    const vectorListList& procC = ibPatch_.ibProcCentres();
    const scalarListList& procGamma = ibPatch_.ibProcGamma();

    const volScalarField& alpha =
        mesh_.lookupObject<volScalarField>("alpha1");
    const scalarField& alphaI = alpha.internalField();
    const Field<Type>& psiI = this->internalField();

    const FieldField<Field, scalar> procAlpha
    (
        ibPatch_.sendAndReceive(alphaI)
    );

    const scalarField* rhoIPtr =
        mesh_.foundObject<volScalarField>("rho")
      ? &mesh_.lookupObject<volScalarField>("rho").internalField()
      : NULL;
    FieldField<Field, scalar> procRho;
    if (rhoIPtr)
    {
        procRho = ibPatch_.sendAndReceive(*rhoIPtr);
    }

    const scalar alphaAir = min
    (
        max(phaseAirAlphaMax_(), scalar(SMALL)),
        scalar(0.49)
    );
    const scalar alphaWater = max
    (
        min(phaseWaterAlphaMin_(), scalar(1 - SMALL)),
        scalar(0.51)
    );
    const scalar boundFactor = max
    (
        phaseBoundFactor_(),
        scalar(1)
    );

    ibGrad_ = ibPatch_.toIbPoints(refGrad_);
    ibValue_.setSize(ibc.size());
    ibValue_ = pTraits<Type>::zero;
    ibSurfaceDensity_.setSize(ibc.size());
    ibSurfaceDensity_ = 0.0;
    if (rhoIPtr)
    {
        forAll (ibc, cellI)
        {
            ibSurfaceDensity_[cellI] = (*rhoIPtr)[ibc[cellI]];
        }
    }

    tmp<Field<Type> > tpolyPsi(new Field<Type>(psiI, ibc));
    Field<Type>& polyPsi = tpolyPsi();
    const Field<Type> fallbackAnchor(polyPsi);

    label counter = 0;
    scalarField error(ibc.size(), 0);
    scalar maxError = 0;
    label nSeparated = 0;
    label nOnePhaseFallback = 0;
    label nMixedFallback = 0;
    label nNoDonorFallback = 0;
    label nBoundedFallback = 0;
    label nQuadraticLs = 0;
    label nLinearLs = 0;

    // Match the original Neumann reconstruction: initialise IB cells from
    // sampling-point values before the iterative least-squares correction.
    setIbCellValues(ibSamplingPointValue());

    do
    {
        counter++;

        const FieldField<Field, Type> procPsi
        (
            ibPatch_.sendAndReceive(psiI)
        );

        scalar maxMagPolyPsi = 0;
        nSeparated = 0;
        nOnePhaseFallback = 0;
        nMixedFallback = 0;
        nNoDonorFallback = 0;
        nBoundedFallback = 0;
        nQuadraticLs = 0;
        nLinearLs = 0;

        forAll (ibc, cellI)
        {
            const label curCell = ibc[cellI];
            const labelList& curCells = ibCellCells[cellI];
            const List<labelPair>& curProcCells =
                ibCellProcCells[cellI];
            const vector& samplingPoint = samplingPoints[cellI];

            Type waterSum = pTraits<Type>::zero;
            Type airSum = pTraits<Type>::zero;
            Type wetSideSum = pTraits<Type>::zero;
            Type drySideSum = pTraits<Type>::zero;
            Type allSum = pTraits<Type>::zero;
            scalar waterRhoSum = 0;
            scalar airRhoSum = 0;
            scalar wetSideRhoSum = 0;
            scalar drySideRhoSum = 0;
            scalar allRhoSum = 0;
            scalar waterWeight = 0;
            scalar airWeight = 0;
            scalar wetSideWeight = 0;
            scalar drySideWeight = 0;
            scalar allWeight = 0;
            scalar phaseAlphaSum = 0;
            scalar maxPressureDonorMagnitude = 0;
            scalar minDonorRho = GREAT;
            scalar maxDonorRho = -GREAT;
            bool hasMixedDonor = false;

            forAll (curCells, donorI)
            {
                const label donorCell = curCells[donorI];

                if (gamma[donorCell] > SMALL)
                {
                    const scalar weight = 1.0/
                    (
                        mag(C[donorCell] - samplingPoint) + SMALL
                    );
                    const scalar donorAlpha = max
                    (
                        min(alphaI[donorCell], scalar(1)),
                        scalar(0)
                    );
                    const scalar donorRho =
                        rhoIPtr ? (*rhoIPtr)[donorCell] : scalar(0);

                    allSum += weight*psiI[donorCell];
                    allRhoSum += weight*donorRho;
                    allWeight += weight;
                    phaseAlphaSum += weight*donorAlpha;
                    maxPressureDonorMagnitude = max
                    (
                        maxPressureDonorMagnitude,
                        mag(psiI[donorCell])
                    );
                    minDonorRho = min(minDonorRho, donorRho);
                    maxDonorRho = max(maxDonorRho, donorRho);

                    if (donorAlpha >= 0.5)
                    {
                        wetSideSum += weight*psiI[donorCell];
                        wetSideRhoSum += weight*donorRho;
                        wetSideWeight += weight;
                    }
                    else
                    {
                        drySideSum += weight*psiI[donorCell];
                        drySideRhoSum += weight*donorRho;
                        drySideWeight += weight;
                    }

                    if (donorAlpha >= alphaWater)
                    {
                        waterSum += weight*psiI[donorCell];
                        waterRhoSum += weight*donorRho;
                        waterWeight += weight;
                    }
                    else if (donorAlpha <= alphaAir)
                    {
                        airSum += weight*psiI[donorCell];
                        airRhoSum += weight*donorRho;
                        airWeight += weight;
                    }
                    else
                    {
                        hasMixedDonor = true;
                    }
                }
            }

            forAll (curProcCells, donorI)
            {
                const label procI = curProcCells[donorI].first();
                const label procCellI = curProcCells[donorI].second();

                if (procGamma[procI][procCellI] > SMALL)
                {
                    const scalar weight = 1.0/
                    (
                        mag(procC[procI][procCellI] - samplingPoint)
                      + SMALL
                    );
                    const scalar donorAlpha = max
                    (
                        min(procAlpha[procI][procCellI], scalar(1)),
                        scalar(0)
                    );
                    const Type& donorValue =
                        procPsi[procI][procCellI];
                    const scalar donorRho =
                        rhoIPtr ? procRho[procI][procCellI] : scalar(0);

                    allSum += weight*donorValue;
                    allRhoSum += weight*donorRho;
                    allWeight += weight;
                    phaseAlphaSum += weight*donorAlpha;
                    maxPressureDonorMagnitude = max
                    (
                        maxPressureDonorMagnitude,
                        mag(donorValue)
                    );
                    minDonorRho = min(minDonorRho, donorRho);
                    maxDonorRho = max(maxDonorRho, donorRho);

                    if (donorAlpha >= 0.5)
                    {
                        wetSideSum += weight*donorValue;
                        wetSideRhoSum += weight*donorRho;
                        wetSideWeight += weight;
                    }
                    else
                    {
                        drySideSum += weight*donorValue;
                        drySideRhoSum += weight*donorRho;
                        drySideWeight += weight;
                    }

                    if (donorAlpha >= alphaWater)
                    {
                        waterSum += weight*donorValue;
                        waterRhoSum += weight*donorRho;
                        waterWeight += weight;
                    }
                    else if (donorAlpha <= alphaAir)
                    {
                        airSum += weight*donorValue;
                        airRhoSum += weight*donorRho;
                        airWeight += weight;
                    }
                    else
                    {
                        hasMixedDonor = true;
                    }
                }
            }

            const bool spansInterface =
                hasMixedDonor
             || (waterWeight > SMALL && airWeight > SMALL);

            const Type oldPolyPsi = polyPsi[cellI];

            if (spansInterface)
            {
                nSeparated++;

                // Sample same-phase donors for the target phase.
                const scalar alphaTarget = min
                (
                    max
                    (
                        phaseAlphaSum/(allWeight + SMALL),
                        scalar(0)
                    ),
                    scalar(1)
                );
                const bool selectWater = (alphaTarget >= 0.5);

                Type separatedValue = fallbackAnchor[cellI];
                scalar separatedRho =
                    rhoIPtr ? (*rhoIPtr)[curCell] : scalar(0);

                if (selectWater && waterWeight > SMALL)
                {
                    separatedValue = waterSum/waterWeight;
                    separatedRho = waterRhoSum/waterWeight;
                }
                else if (!selectWater && airWeight > SMALL)
                {
                    separatedValue = airSum/airWeight;
                    separatedRho = airRhoSum/airWeight;
                }
                else if (selectWater && wetSideWeight > SMALL)
                {
                    separatedValue = wetSideSum/wetSideWeight;
                    separatedRho = wetSideRhoSum/wetSideWeight;
                    nOnePhaseFallback++;
                }
                else if (!selectWater && drySideWeight > SMALL)
                {
                    separatedValue = drySideSum/drySideWeight;
                    separatedRho = drySideRhoSum/drySideWeight;
                    nOnePhaseFallback++;
                }
                else if (allWeight > SMALL)
                {
                    separatedValue = allSum/allWeight;
                    separatedRho = allRhoSum/allWeight;
                    nMixedFallback++;
                }
                else
                {
                    nNoDonorFallback++;
                }

                polyPsi[cellI] = separatedValue;
                ibValue_[cellI] =
                    separatedValue
                  + ibGrad_[cellI]*ibPatch_.ibDelta()[cellI];
                ibSurfaceDensity_[cellI] = separatedRho;
            }
            else
            {
                const scalarRectangularMatrix& curInvMatrix =
                    stableMatrices[cellI];
                const label fitOrder = stableOrders[cellI];
                const labelList& fitCells = stableCellCells[cellI];
                const List<labelPair>& fitProcCells = stableProcCells[cellI];
                Field<Type> coeffs
                (
                    curInvMatrix.n(),
                    pTraits<Type>::zero
                );
                Field<Type> source
                (
                    fitCells.size() + 1 + fitProcCells.size(),
                    pTraits<Type>::zero
                );

                label pointID = 0;
                forAll (fitCells, donorI)
                {
                    source[pointID++] = psiI[fitCells[donorI]];
                }

                forAll (fitProcCells, donorI)
                {
                    source[pointID++] = procPsi
                    [
                        fitProcCells[donorI].first()
                    ]
                    [
                        fitProcCells[donorI].second()
                    ];
                }

                // The operator rows are local donors, remote donors, then the
                // independent wall constraint.  Its normalised derivative
                // source therefore carries one factor of the local length.
                source[pointID++] = ibGrad_[cellI]*stableScales[cellI];

                forAll (coeffs, coeffI)
                {
                    forAll (source, sourceI)
                    {
                        coeffs[coeffI] +=
                            curInvMatrix[coeffI][sourceI]*source[sourceI];
                    }
                }

                const vector ibR =
                    (C[curCell] - ibp[cellI])/stableScales[cellI];

                if (fitOrder == 2)
                {
                    nQuadraticLs++;
                    polyPsi[cellI] =
                        coeffs[0]
                      + coeffs[1]*ibR.x()
                      + coeffs[2]*ibR.y()
                      + coeffs[3]*ibR.x()*ibR.y()
                      + coeffs[4]*sqr(ibR.x())
                      + coeffs[5]*sqr(ibR.y());

                    if (mesh_.nGeometricD() == 3)
                    {
                        polyPsi[cellI] +=
                            coeffs[6]*ibR.z()
                          + coeffs[7]*ibR.x()*ibR.z()
                          + coeffs[8]*ibR.y()*ibR.z()
                          + coeffs[9]*sqr(ibR.z());
                    }
                }
                else if (fitOrder == 1)
                {
                    nLinearLs++;
                    polyPsi[cellI] =
                        coeffs[0]
                      + coeffs[1]*ibR.x()
                      + coeffs[2]*ibR.y();

                    if (mesh_.nGeometricD() == 3)
                    {
                        polyPsi[cellI] += coeffs[3]*ibR.z();
                    }
                }

                if (fitOrder > 0)
                {
                    ibValue_[cellI] = coeffs[0];

                    if (rhoIPtr)
                    {
                        scalar lsRho = 0.0;
                        label rhoPointID = 0;
                        forAll (fitCells, donorI)
                        {
                            lsRho +=
                                curInvMatrix[0][rhoPointID++]
                               *(*rhoIPtr)[fitCells[donorI]];
                        }
                        forAll (fitProcCells, donorI)
                        {
                            lsRho +=
                                curInvMatrix[0][rhoPointID++]
                               *procRho
                                [
                                    fitProcCells[donorI].first()
                                ]
                                [
                                    fitProcCells[donorI].second()
                                ];
                        }

                        if (minDonorRho <= maxDonorRho)
                        {
                            lsRho = min(max(lsRho, minDonorRho), maxDonorRho);
                        }
                        ibSurfaceDensity_[cellI] = lsRho;
                    }
                }

                const scalar samplingDistance =
                    mag(samplingPoint - ibp[cellI]);
                const scalar donorScale =
                    maxPressureDonorMagnitude
                  + mag(ibGrad_[cellI]*samplingDistance)
                  + SMALL;

                if
                (
                    fitOrder == 0
                 || allWeight <= SMALL
                 || !(mag(polyPsi[cellI]) <= boundFactor*donorScale)
                 || !(mag(ibValue_[cellI]) <= boundFactor*donorScale)
                )
                {
                    const Type boundedValue = allWeight > SMALL
                      ? allSum/allWeight
                      : fallbackAnchor[cellI];

                    polyPsi[cellI] = boundedValue;
                    ibValue_[cellI] =
                        boundedValue
                      + ibGrad_[cellI]*ibPatch_.ibDelta()[cellI];
                    ibSurfaceDensity_[cellI] =
                        allWeight > SMALL
                      ? allRhoSum/allWeight
                      : (rhoIPtr ? (*rhoIPtr)[curCell] : scalar(0));

                    if (fitOrder == 2)
                    {
                        nQuadraticLs--;
                    }
                    else if (fitOrder == 1)
                    {
                        nLinearLs--;
                    }
                    nBoundedFallback++;
                }
            }

            error[cellI] = mag(polyPsi[cellI] - oldPolyPsi);
        }

        setIbCellValues(polyPsi);

        if (!polyPsi.empty())
        {
            maxMagPolyPsi = max(mag(polyPsi));
        }

        reduce(maxMagPolyPsi, maxOp<scalar>());
        error /= maxMagPolyPsi + SMALL;

        maxError = 0;
        if (!polyPsi.empty())
        {
            maxError = max(error);
        }
        reduce(maxError, maxOp<scalar>());
    }
    while (maxError > bcTolerance_() && counter < nBcIter_());

    reduce(nSeparated, sumOp<label>());
    reduce(nOnePhaseFallback, sumOp<label>());
    reduce(nMixedFallback, sumOp<label>());
    reduce(nNoDonorFallback, sumOp<label>());
    reduce(nBoundedFallback, sumOp<label>());
    reduce(nQuadraticLs, sumOp<label>());
    reduce(nLinearLs, sumOp<label>());

    if (phaseSeparatedReport_() && Pstream::master())
    {
        InfoIn
        (
            "immersedBoundaryFvPatchField<Type>::"
            "imposePhaseSeparatedPressureCondition() const"
        )   << this->dimensionedInternalField().name()
            << ": phase-separated IB cells = " << nSeparated
            << ", one-phase fallbacks = " << nOnePhaseFallback
            << ", mixed-cell fallbacks = " << nMixedFallback
            << ", no-donor fallbacks = " << nNoDonorFallback
            << ", bounded-LS fallbacks = " << nBoundedFallback
            << ", quadratic live-LS = " << nQuadraticLs
            << ", linear live-LS = " << nLinearLs
            << endl;
    }

    ibUpdateTimeIndex_ = ibPatch_.boundaryMesh().mesh().time().timeIndex();
    ibMotionIndex_ = ibPatch_.ibPolyPatch().motionIndex();
    ibSurfaceDensityValid_ = true;

    return tpolyPsi;
}


// Recover total static pressure p at IB cells and surface hit points by adding
// the local hydrostatic head to the reconstructed reduced pressure pd.
template<class Type>
bool immersedBoundaryFvPatchField<Type>::
reconstructHydrostaticPressureFromPd() const
{
    if (!isScalarPatchFieldType<Type>())
    {
        return false;
    }

    if
    (
        !mesh_.foundObject<volScalarField>("pd")
     || !mesh_.foundObject<uniformDimensionedVectorField>("g")
    )
    {
        return false;
    }

    const volScalarField& pd = mesh_.lookupObject<volScalarField>("pd");
    const label patchI = this->patch().index();

    if
    (
        !isA<immersedBoundaryFvPatchField<scalar> >
        (
            pd.boundaryField()[patchI]
        )
    )
    {
        return false;
    }

    const immersedBoundaryFvPatchField<scalar>& pdPatch =
        refCast<const immersedBoundaryFvPatchField<scalar> >
        (
            pd.boundaryField()[patchI]
        );

    bool needPdRefresh = !pdPatch.hasIbSurfaceDensity();
    reduce(needPdRefresh, orOp<bool>());
    if (needPdRefresh)
    {
        const_cast<volScalarField&>(pd).correctBoundaryConditions();
    }

    const vector gVec =
        mesh_.lookupObject<uniformDimensionedVectorField>("g").value();
    const labelList& ibc = ibPatch_.ibCells();
    const vectorField& ibp = ibPatch_.ibPoints();
    const vectorField& C = mesh_.cellCentres();
    const scalarField& pdI = pd.internalField();
    const scalarField& pdSurf = pdPatch.ibValue();
    const scalarField& rhoSurf = pdPatch.ibSurfaceDensity();

    ibGrad_ = ibPatch_.toIbPoints(refGrad_);
    ibValue_.setSize(ibc.size());

    scalarField pCell(ibc.size(), 0.0);
    scalarField pSurf(ibc.size(), 0.0);

    forAll (ibc, cellI)
    {
        const label curCell = ibc[cellI];
        const scalar rhoVal =
            cellI < rhoSurf.size() ? rhoSurf[cellI] : scalar(0);
        const scalar pdSurfVal =
            cellI < pdSurf.size() ? pdSurf[cellI] : pdI[curCell];

        pCell[cellI] = pdI[curCell] + rhoVal*(gVec & C[curCell]);
        pSurf[cellI] = pdSurfVal + rhoVal*(gVec & ibp[cellI]);
    }

    Field<Type> polyPsi(ibc.size(), pTraits<Type>::zero);
    assignScalarFieldToGenericField(polyPsi, pCell);
    assignScalarFieldToGenericField(ibValue_, pSurf);
    setIbCellValues(polyPsi);

    ibUpdateTimeIndex_ = ibPatch_.boundaryMesh().mesh().time().timeIndex();
    ibMotionIndex_ = ibPatch_.ibPolyPatch().motionIndex();

    return true;
}


template<class Type>
Foam::tmp<Foam::Field<Type> >
immersedBoundaryFvPatchField<Type>::imposeDirichletCondition() const
{
    // Get addressing
    const labelList& ibc = ibPatch_.ibCells();
    const labelListList& ibCellCells = ibPatch_.ibCellCells();
    const List<List<labelPair> >& ibCellProcCells = ibPatch_.ibCellProcCells();
    const PtrList<scalarRectangularMatrix>& invMat =
        ibPatch_.invDirichletMatrices();

    const vectorField& ibp = ibPatch_.ibPoints();

    // Note: the algorithm is originally written with inward-facing normals
    // and subsequently changed: IB surface normals point outwards
    // HJ, 21/May/2012
    const vectorField& ibn = ibPatch_.ibNormals();

    // Collect Dirichlet values from IB triagulation
    ibValue_ = ibPatch_.toIbPoints(refValue_);

    // Reset the size and value of snGrad
    ibGrad_.setSize(ibc.size());
    ibGrad_ = pTraits<Type>::zero;

    // Get access to internal field
    const Field<Type>& psiI = this->internalField();

    // Collect polynomially interpolated values in IB cells
    tmp<Field<Type> > tpolyPsi(new Field<Type>(psiI, ibc));
    Field<Type>& polyPsi = tpolyPsi();

    const vectorField& C = mesh_.cellCentres();

    // Dimension the matrix
    label nCoeffs = 5;
    if (mesh_.nGeometricD() == 3)
    {
        nCoeffs += 4;
    }

    label counter = 0;
    scalarField error(ibc.size(), 0);

    // Note
    // In parallel, some processors will have IB cells and others will not.
    // Therefore, special reduce is needed instead of gMax.
    // HJ, 7/Dec/2012
    scalar maxError = 0;

    do
    {
        counter++;

        // Parallel communication for psi
        FieldField<Field, Type> procPsi = ibPatch_.sendAndReceive(psiI);

        // Prepare error normalisation
        scalar maxMagPolyPsi = 0;

        forAll (ibc, cellI)
        {
            label curCell = ibc[cellI];

            const labelList& curCells = ibCellCells[cellI];

            const List<labelPair>& curProcCells = ibCellProcCells[cellI];

            const scalarRectangularMatrix& curInvMatrix = invMat[cellI];

            Field<Type> coeffs
            (
                curInvMatrix.n(),
                pTraits<Type>::zero
            );
            Field<Type> source
            (
                curCells.size() + curProcCells.size(),
                pTraits<Type>::zero
            );

            label pointID = 0;
            for (label i = 0; i < curCells.size(); i++)
            {
                source[pointID++] = psiI[curCells[i]] - ibValue_[cellI];
            }

            for (label i = 0; i < curProcCells.size(); i++)
            {
                source[pointID++] =
                    procPsi
                    [
                        curProcCells[i].first()
                    ]
                    [
                        curProcCells[i].second()
                    ]
                  - ibValue_[cellI];
            }

            forAll (coeffs, i)
            {
                for (label j = 0; j < source.size(); j++)
                {
                    coeffs[i] += curInvMatrix[i][j]*source[j];
                }
            }

            Type oldPolyPsi = polyPsi[cellI];

            vector R =  C[curCell] - ibp[cellI];

            if (coeffs.size() == nCoeffs)
            {
                polyPsi[cellI] =
                    ibValue_[cellI]
                  + coeffs[0]*R.x()
                  + coeffs[1]*R.y()
                  + coeffs[2]*R.x()*R.y()
                  + coeffs[3]*sqr(R.x())
                  + coeffs[4]*sqr(R.y());

                if (mesh_.nGeometricD() == 3)
                {
                    polyPsi[cellI] +=
                        coeffs[5]*R.z()
                      + coeffs[6]*R.x()*R.z()
                      + coeffs[7]*R.y()*R.z()
                      + coeffs[8]*sqr(R.z());
                }

                // Change of sign of ibn
                ibGrad_[cellI] =
                   -coeffs[0]*ibn[cellI].x()
                  - coeffs[1]*ibn[cellI].y();

                if (mesh_.nGeometricD() == 3)
                {
                    // Change of sign of ibn
                    ibGrad_[cellI] +=
                        -coeffs[5]*ibn[cellI].z();
                }
            }
            else
            {
                polyPsi[cellI] =
                    ibValue_[cellI]
                  + coeffs[0]*R.x()
                  + coeffs[1]*R.y();

                ibGrad_[cellI] =
                   -coeffs[0]*ibn[cellI].x()
                  - coeffs[1]*ibn[cellI].y();

                if (mesh_.nGeometricD() == 3)
                {
                    polyPsi[cellI] += coeffs[2]*R.z();
                    ibGrad_[cellI] +=
                        -coeffs[2]*ibn[cellI].z();
                }
            }

            error[cellI] = mag(polyPsi[cellI] - oldPolyPsi);
        }

        // Insert polynomial values into the internal field
        setIbCellValues(polyPsi);

        // Parallelisation fixes.  HJ, 7/Dec/2012

        // Reduce max polyPsi
        if (!polyPsi.empty())
        {
            maxMagPolyPsi = max(mag(polyPsi));
        }
        else
        {
            // No IB cells
            maxMagPolyPsi = 0;
        }

        reduce(maxMagPolyPsi, maxOp<scalar>());

        error /= maxMagPolyPsi + SMALL;

        // Reduce max error
        if (!polyPsi.empty())
        {
            maxError = max(error);
        }
        else
        {
            // No IB cells
            maxError = 0;
        }

        reduce(maxError, maxOp<scalar>());
    }
    while (maxError > bcTolerance_ && counter < nBcIter_);

    if (counter == nBcIter_() && debug)
    {
        InfoIn
        (
            "template<class Type>\n"
            "tmp<Foam::Field<Type> >\n"
            "immersedBoundaryFvPatchField<Type>::"
            "imposeDirichletCondition() const"
        )   << this->dimensionedInternalField().name()
            << " for patch " << this->patch().name()
            << ", error, max: " << gMax(error)
            << ", min: " << gMin(error)
            << ", avg: "  << gAverage(error) << endl;
    }

    ibUpdateTimeIndex_ = ibPatch_.boundaryMesh().mesh().time().timeIndex();
    ibMotionIndex_ = ibPatch_.ibPolyPatch().motionIndex();

    return tpolyPsi;
}


template<class Type>
Foam::tmp<Foam::Field<Type> >
immersedBoundaryFvPatchField<Type>::imposeNeumannCondition() const
{
    const labelList& ibc = ibPatch_.ibCells();
    const labelListList& liveCells = ibPatch_.stableLsCellCells();
    const List<List<labelPair> >& liveProcCells =
        ibPatch_.stableLsCellProcCells();
    const scalarField& stableScales = ibPatch_.stableLsScales();
    const PtrList<scalarRectangularMatrix>& stableMatrices =
        ibPatch_.stableLsNeumannMatrices();
    const labelList& stableOrders = ibPatch_.stableLsNeumannOrders();
    const vectorField& ibp = ibPatch_.ibPoints();
    const vectorField& ibn = ibPatch_.ibNormals();
    const vectorField& C = mesh_.cellCentres();

    ibGrad_ = ibPatch_.toIbPoints(refGrad_);
    ibValue_.setSize(ibc.size());
    ibValue_ = pTraits<Type>::zero;

    const Field<Type>& psiI = this->internalField();
    tmp<Field<Type> > tpolyPsi(new Field<Type>(psiI, ibc));
    Field<Type>& polyPsi = tpolyPsi();
    const Field<Type> fallbackAnchor(polyPsi);
    const word& fieldName = this->dimensionedInternalField().name();
    const bool boundAlpha = fieldName == "alpha1";
    const scalar fitBoundFactor = max(phaseBoundFactor_(), scalar(1));

    label counter = 0;
    scalarField error(ibc.size(), 0);
    scalar maxError = 0;
    label nQuadraticLs = 0;
    label nLinearLs = 0;
    label nIdwFallback = 0;
    label nNoDonorFallback = 0;
    label nBoundedFallback = 0;
    label nAlphaClamped = 0;

    // Preserve the native initialisation while replacing its fragile inverse
    // with the live-fluid SVD-qualified StableLS operators.
    setIbCellValues(ibSamplingPointValue());

    do
    {
        counter++;
        const FieldField<Field, Type> procPsi
        (
            ibPatch_.sendAndReceive(psiI)
        );
        scalar maxMagPolyPsi = 0;

        nQuadraticLs = 0;
        nLinearLs = 0;
        nIdwFallback = 0;
        nNoDonorFallback = 0;
        nBoundedFallback = 0;
        nAlphaClamped = 0;

        forAll (ibc, cellI)
        {
            const label curCell = ibc[cellI];
            const labelList& fitCells = liveCells[cellI];
            const List<labelPair>& fitProcCells = liveProcCells[cellI];
            const scalarRectangularMatrix& curInvMatrix =
                stableMatrices[cellI];
            const label fitOrder = stableOrders[cellI];
            const Type oldPolyPsi = polyPsi[cellI];

            Type donorSum = pTraits<Type>::zero;
            scalar donorWeight = 0;
            scalar maxDonorMagnitude = 0;
            const scalar distanceFloor =
                0.1*stableScales[cellI] + ROOTVSMALL;

            forAll (fitCells, donorI)
            {
                const label donorCell = fitCells[donorI];
                const scalar weight = 1
                  /(mag(C[donorCell] - C[curCell]) + distanceFloor);
                const Type adjustedDonor =
                    psiI[donorCell]
                  + ibGrad_[cellI]
                   *(ibn[cellI] & (C[donorCell] - C[curCell]));
                donorSum += weight*adjustedDonor;
                donorWeight += weight;
                maxDonorMagnitude = max
                (
                    maxDonorMagnitude,
                    mag(psiI[donorCell])
                );
            }

            forAll (fitProcCells, donorI)
            {
                const label procI = fitProcCells[donorI].first();
                const label procCellI = fitProcCells[donorI].second();
                const Type donorValue = procPsi[procI][procCellI];
                const vector& donorCentre =
                    ibPatch_.ibProcCentres()[procI][procCellI];
                const scalar weight = 1
                  /(mag(donorCentre - C[curCell]) + distanceFloor);
                const Type adjustedDonor =
                    donorValue
                  + ibGrad_[cellI]
                   *(ibn[cellI] & (donorCentre - C[curCell]));
                donorSum += weight*adjustedDonor;
                donorWeight += weight;
                maxDonorMagnitude = max
                (
                    maxDonorMagnitude,
                    mag(donorValue)
                );
            }

            if (fitOrder > 0)
            {
                Field<Type> coeffs
                (
                    curInvMatrix.n(),
                    pTraits<Type>::zero
                );
                Field<Type> source
                (
                    fitCells.size() + fitProcCells.size() + 1,
                    pTraits<Type>::zero
                );

                label pointID = 0;
                forAll (fitCells, donorI)
                {
                    source[pointID++] = psiI[fitCells[donorI]];
                }
                forAll (fitProcCells, donorI)
                {
                    source[pointID++] = procPsi
                    [
                        fitProcCells[donorI].first()
                    ]
                    [
                        fitProcCells[donorI].second()
                    ];
                }
                source[pointID++] =
                    ibGrad_[cellI]*stableScales[cellI];

                forAll (coeffs, coeffI)
                {
                    forAll (source, sourceI)
                    {
                        coeffs[coeffI] +=
                            curInvMatrix[coeffI][sourceI]*source[sourceI];
                    }
                }

                const vector ibR =
                    (C[curCell] - ibp[cellI])/stableScales[cellI];

                if (fitOrder == 2)
                {
                    nQuadraticLs++;
                    polyPsi[cellI] =
                        coeffs[0]
                      + coeffs[1]*ibR.x()
                      + coeffs[2]*ibR.y()
                      + coeffs[3]*ibR.x()*ibR.y()
                      + coeffs[4]*sqr(ibR.x())
                      + coeffs[5]*sqr(ibR.y());

                    if (mesh_.nGeometricD() == 3)
                    {
                        polyPsi[cellI] +=
                            coeffs[6]*ibR.z()
                          + coeffs[7]*ibR.x()*ibR.z()
                          + coeffs[8]*ibR.y()*ibR.z()
                          + coeffs[9]*sqr(ibR.z());
                    }
                }
                else
                {
                    nLinearLs++;
                    polyPsi[cellI] =
                        coeffs[0]
                      + coeffs[1]*ibR.x()
                      + coeffs[2]*ibR.y();

                    if (mesh_.nGeometricD() == 3)
                    {
                        polyPsi[cellI] += coeffs[3]*ibR.z();
                    }
                }

                ibValue_[cellI] = coeffs[0];

                const scalar acceptedScale =
                    maxDonorMagnitude
                  + mag(ibGrad_[cellI]*stableScales[cellI])
                  + SMALL;

                if
                (
                    !(mag(polyPsi[cellI]) <=
                        fitBoundFactor*acceptedScale)
                 || !(mag(ibValue_[cellI]) <=
                        fitBoundFactor*acceptedScale)
                )
                {
                    polyPsi[cellI] = donorWeight > SMALL
                      ? donorSum/donorWeight
                      : fallbackAnchor[cellI];
                    ibValue_[cellI] =
                        polyPsi[cellI]
                      + ibGrad_[cellI]
                       *(ibn[cellI] & (C[curCell] - ibp[cellI]));

                    if (fitOrder == 2)
                    {
                        nQuadraticLs--;
                    }
                    else
                    {
                        nLinearLs--;
                    }
                    nBoundedFallback++;
                }
            }
            else if (donorWeight > SMALL)
            {
                polyPsi[cellI] = donorSum/donorWeight;
                ibValue_[cellI] =
                    polyPsi[cellI]
                  + ibGrad_[cellI]
                   *(ibn[cellI] & (C[curCell] - ibp[cellI]));
                nIdwFallback++;
            }
            else
            {
                polyPsi[cellI] = fallbackAnchor[cellI];
                ibValue_[cellI] =
                    polyPsi[cellI]
                  + ibGrad_[cellI]
                   *(ibn[cellI] & (C[curCell] - ibp[cellI]));
                nNoDonorFallback++;
            }

            if (boundAlpha)
            {
                const Type unboundedValue = polyPsi[cellI];
                polyPsi[cellI] =
                    boundGenericAlphaValue<Type>(polyPsi[cellI]);
                ibValue_[cellI] =
                    boundGenericAlphaValue<Type>(ibValue_[cellI]);

                if (mag(polyPsi[cellI] - unboundedValue) > SMALL)
                {
                    nAlphaClamped++;
                }
            }

            error[cellI] = mag(polyPsi[cellI] - oldPolyPsi);
        }

        setIbCellValues(polyPsi);
        if (!polyPsi.empty())
        {
            maxMagPolyPsi = max(mag(polyPsi));
        }
        reduce(maxMagPolyPsi, maxOp<scalar>());
        error /= maxMagPolyPsi + SMALL;
        maxError = 0;
        if (!polyPsi.empty())
        {
            maxError = max(error);
        }
        reduce(maxError, maxOp<scalar>());
    }
    while (maxError > bcTolerance_() && counter < nBcIter_());

    reduce(nQuadraticLs, sumOp<label>());
    reduce(nLinearLs, sumOp<label>());
    reduce(nIdwFallback, sumOp<label>());
    reduce(nNoDonorFallback, sumOp<label>());
    reduce(nBoundedFallback, sumOp<label>());
    reduce(nAlphaClamped, sumOp<label>());

    if (phaseSeparatedReport_() && Pstream::master())
    {
        InfoIn
        (
            "immersedBoundaryFvPatchField<Type>::"
            "imposeNeumannCondition() const"
        )   << fieldName
            << ": generic live-Neumann quadratic = " << nQuadraticLs
            << ", linear = " << nLinearLs
            << ", zero-order IDW = " << nIdwFallback
            << ", no-donor retained = " << nNoDonorFallback
            << ", bounded-fit fallback = " << nBoundedFallback
            << ", alpha clamps = " << nAlphaClamped << endl;
    }

    if (counter == nBcIter_() && debug)
    {
        InfoIn
        (
            "template<class Type>\n"
            "tmp<Foam::Field<Type> >\n"
            "immersedBoundaryFvPatchField<Type>::"
            "imposeNeumannCondition() const"
        )   << this->dimensionedInternalField().name()
            << " for patch " << this->patch().name()
            << ", error, max: " << gMax(error)
            << ", min: " << gMin(error)
            << ", avg: "  << gAverage(error) << endl;
    }

    ibUpdateTimeIndex_ = ibPatch_.boundaryMesh().mesh().time().timeIndex();
    ibMotionIndex_ = ibPatch_.ibPolyPatch().motionIndex();

    return tpolyPsi;
}


template<class Type>
void immersedBoundaryFvPatchField<Type>::imposeDeadCondition()
{
    const labelList& dc = ibPatch_.deadCells();

//     Info<< "Dead condition for " << dc.size()  << " cells of field "
//         << this->dimensionedInternalField().name()
//         << " set to value " << deadCellValue_
//         << endl;

    // Get non-const access to internal field
    Field<Type>& psiI = const_cast<Field<Type>&>(this->internalField());

    forAll (dc, dcI)
    {
        psiI[dc[dcI]] = deadCellValue_;
    }
}


template<class Type>
void immersedBoundaryFvPatchField<Type>::correctDiag
(
    fvMatrix<Type>& eqn
) const
{
    scalarField& Diag = eqn.diag();

    const labelList& dce = ibPatch_.deadCellsExt();

    // Estimate diagonal in live cells
    scalar liveDiag = 1;

    if (dce.size() < Diag.size())
    {
        liveDiag = gSumMag(Diag)/(Diag.size() - dce.size());

        // Correct for sign
        liveDiag *= sign(gMax(Diag));
    }

    forAll (dce, cellI)
    {
        if (mag(Diag[dce[cellI]]) < SMALL)
        {
            Diag[dce[cellI]] = liveDiag;
        }
    }
}


template<class Type>
void immersedBoundaryFvPatchField<Type>::correctOffDiag
(
    fvMatrix<Type>& eqn
) const
{
    // Calculate gradient contribution
    const labelList& ibFaces = ibPatch_.ibFaces();
    const labelList& ibFaceCells = ibPatch_.ibFaceCells();

    const scalarField& ibGamma = ibPatch_.gamma().internalField();

    const unallocLabelList& own = mesh_.owner();
    const unallocLabelList& nei = mesh_.neighbour();

    // Get delta coefficients
    const surfaceScalarField& dc = mesh_.deltaCoeffs();
    const scalarField& dcI = dc.internalField();

    if (eqn.symmetric())
    {
        scalarField& diag = eqn.diag();
        scalarField& upper = eqn.upper();
        Field<Type>& source = eqn.source();

//         Info<< "Symmetric correctOffDiag for field "
//             << this->dimensionedInternalField().name() << endl;

        forAll (ibFaces, faceI)
        {
            const label curFace = ibFaces[faceI];

            if (curFace < nei.size())
            {
                // Internal face.  One side is an ibCell and another is a
                // live cell. Add gradient to the source of the live cell
                // and kill the off-diagonal coefficient
                if (ibGamma[own[curFace]] > SMALL)
                {
                    diag[own[curFace]] += upper[curFace];

                    source[own[curFace]] +=
                        upper[curFace]*ibGrad_[ibFaceCells[faceI]]
                        /dcI[curFace];
                }
                else
                {
                    diag[nei[curFace]] += upper[curFace];

                    source[nei[curFace]] -=
                        upper[curFace]*ibGrad_[ibFaceCells[faceI]]
                        /dcI[curFace];
                }

                upper[curFace] = 0;
            }
            else
            {
                // else MPH
                label patchi = mesh_.boundaryMesh().whichPatch(curFace);

                if (!eqn.internalCoeffs()[patchi].empty())
                {
                    label patchFacei =
                        mesh_.boundaryMesh()[patchi].whichFace(curFace);

                    eqn.internalCoeffs()[patchi][patchFacei] =
                        pTraits<Type>::zero;

                    eqn.boundaryCoeffs()[patchi][patchFacei] =
                        pTraits<Type>::zero;

                    // Check if the live cell is on local or neighbour side
                    // HJ, 7/Dec/2012
                    if (ibFaceCells[faceI] > -1)
                    {
                        if (ibGamma[ibFaceCells[faceI]] > SMALL)
                        {
                            source[ibFaceCells[faceI]] +=
                                ibGrad_[ibFaceCells[faceI]]
                                /dc.boundaryField()[patchi][patchFacei];
                        }
                    }
                }
            }
        }
    }
    else if (eqn.asymmetric())
    {
        scalarField& diag = eqn.diag();
        scalarField& upper = eqn.upper();
        scalarField& lower = eqn.lower();
        Field<Type>& source = eqn.source();

//         Info<< "Asymmetric correctOffDiag for field "
//             << this->dimensionedInternalField().name() << endl;

        forAll (ibFaces, faceI)
        {
            const label curFace = ibFaces[faceI];

            if (curFace < nei.size())
            {
                // Internal face.  One side is an ibCell and another is a
                // live cell. Add gradient to the source of the live cell
                // and kill the off-diagonal coefficient
                if (ibGamma[own[curFace]] > SMALL)
                {
                    diag[own[curFace]] += upper[curFace];

                    source[own[curFace]] +=
                        upper[curFace]*ibGrad_[ibFaceCells[faceI]]/dcI[faceI];
                }
                else
                {
                    diag[nei[curFace]] += lower[curFace];

                    source[nei[curFace]] -=
                        lower[curFace]*ibGrad_[ibFaceCells[faceI]]/dcI[faceI];
                }

                upper[curFace] = 0;
                lower[curFace] = 0;
            }
            else
            {
                // else MPH
                label patchi = mesh_.boundaryMesh().whichPatch(curFace);

                if (!eqn.internalCoeffs()[patchi].empty())
                {
                    label patchFacei =
                        mesh_.boundaryMesh()[patchi].whichFace(curFace);

                    eqn.internalCoeffs()[patchi][patchFacei] =
                        pTraits<Type>::zero;

                    eqn.boundaryCoeffs()[patchi][patchFacei] =
                        pTraits<Type>::zero;

                    // Check if the live cell is on local or neighbour side
                    // HJ, 7/Dec/2012
                    if (ibFaceCells[faceI] > -1)
                    {
                        if (ibGamma[ibFaceCells[faceI]] > SMALL)
                        {
                            source[ibFaceCells[faceI]] +=
                                ibGrad_[ibFaceCells[faceI]]
                                /dc.boundaryField()[patchi][patchFacei];
                        }
                    }
                }
            }
        }
    }

    // Note: potentially deal with face flux correction ptr.
    // HJ, 16/Apr/2012
}


// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

template<class Type>
bool immersedBoundaryFvPatchField<Type>::motionUpdateRequired() const
{
    if (ibMotionIndex_ != ibPatch_.ibPolyPatch().motionIndex())
    {
        return true;
    }

    if
    (
        ibPatch_.movingIb()
     || ibPatch_.boundaryMesh().mesh().moving()
    )
    {
        if
        (
            ibUpdateTimeIndex_
         != ibPatch_.boundaryMesh().mesh().time().timeIndex()
        )
        {
            // Mesh is moving and current time has not been updated
            return true;
        }
    }

    return false;
}


template<class Type>
void immersedBoundaryFvPatchField<Type>::motionUpdate() const
{
    // Motion update, clear data related to immersed boundary points
    ibValue_.clear();
    ibGrad_.clear();
    ibSurfaceDensity_.clear();
    ibSurfaceDensityValid_ = false;

    // Record motion update time and IB motion index
    ibUpdateTimeIndex_ = ibPatch_.boundaryMesh().mesh().time().timeIndex();
    ibMotionIndex_ = ibPatch_.ibPolyPatch().motionIndex();
}


template<class Type>
void immersedBoundaryFvPatchField<Type>::setIbCellValues
(
    const Field<Type>& ibcValues
) const
{
    const labelList& ibc = ibPatch_.ibCells();

    if (ibcValues.size() != ibc.size())
    {
        FatalErrorIn
        (
            "template<class Type>\n"
            "void immersedBoundaryFvPatchField<Type>::setIbCellValues\n"
            "(\n"
            "    const Field<Type>& ibcValues\n"
            ") const"
        )   << "Size of ibcValues field not equal to the number of IB cells."
            << nl << "ibcValues: " << ibcValues.size()
            << " ibc: " << ibc.size()
            << abort(FatalError);
    }

    // Get non-const access to internal field
    Field<Type>& psiI = const_cast<Field<Type>&>(this->internalField());

    forAll (ibcValues, cellI)
    {
        psiI[ibc[cellI]] = ibcValues[cellI];
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
immersedBoundaryFvPatchField<Type>::immersedBoundaryFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF
)
:
    fvPatchField<Type>(p, iF),
    ibPatch_(refCast<const immersedBoundaryFvPatch>(p)),
    mesh_(p.boundaryMesh().mesh()),
    refValue_(ibPatch_.ibMesh().size(), pTraits<Type>::zero),
    refGrad_(ibPatch_.ibMesh().size(), pTraits<Type>::zero),
    fixesValue_(false),
    setDeadCellValue_(false),
    deadCellValue_(pTraits<Type>::zero),
    ibUpdateTimeIndex_(-1),
    ibMotionIndex_(-1),
    ibValue_(),
    ibGrad_(),
    ibSurfaceDensity_(),
    ibSurfaceDensityValid_(false)
{}


template<class Type>
immersedBoundaryFvPatchField<Type>::immersedBoundaryFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const dictionary& dict
)
:
    fvPatchField<Type>(p, iF, dict),
    ibPatch_(refCast<const immersedBoundaryFvPatch>(p)),
    mesh_(p.boundaryMesh().mesh()),
    refValue_("refValue", dict, ibPatch_.ibMesh().size()),
    refGrad_("refGradient", dict, ibPatch_.ibMesh().size()),
    fixesValue_(dict.lookup("fixesValue")),
    setDeadCellValue_(dict.lookup("setDeadCellValue")),
    deadCellValue_(pTraits<Type>(dict.lookup("deadCellValue"))),
    ibUpdateTimeIndex_(-1),
    ibMotionIndex_(-1),
    ibValue_(),
    ibGrad_(),
    ibSurfaceDensity_(),
    ibSurfaceDensityValid_(false)
{
    if (!isType<immersedBoundaryFvPatch>(p))
    {
        FatalIOErrorIn
        (
            "immersedBoundaryFvPatchField<Type>::"
            "immersedBoundaryFvPatchField\n"
            "(\n"
            "    const fvPatch& p,\n"
            "    const Field<Type>& field,\n"
            "    const dictionary& dict\n"
            ")\n",
            dict
        )   << "\n    patch type '" << p.type()
            << "' not constraint type '" << typeName << "'"
            << "\n    for patch " << p.name()
            << " of field " << this->dimensionedInternalField().name()
            << " in file " << this->dimensionedInternalField().objectPath()
            << exit(FatalIOError);
    }
}


template<class Type>
immersedBoundaryFvPatchField<Type>::immersedBoundaryFvPatchField
(
    const immersedBoundaryFvPatchField<Type>& ptf,
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fvPatchField<Type>(ptf, p, iF, mapper),
    ibPatch_(refCast<const immersedBoundaryFvPatch>(p)),
    mesh_(p.boundaryMesh().mesh()),
    refValue_(ptf.refValue()),
    refGrad_(ptf.refGrad()),
    fixesValue_(ptf.fixesValue()),
    setDeadCellValue_(ptf.setDeadCellValue_),
    deadCellValue_(ptf.deadCellValue_),
    ibUpdateTimeIndex_(-1),
    ibMotionIndex_(-1),
    ibValue_(),
    ibGrad_(),
    ibSurfaceDensity_(),
    ibSurfaceDensityValid_(false)
{
    // Note: NO MAPPING.  Fields are created on the immersed boundary
    // HJ, 12/Apr/2012
    if (!isType<immersedBoundaryFvPatch>(p))
    {
        FatalErrorIn
        (
            "immersedBoundaryFvPatchField<Type>::"
            "immersedBoundaryFvPatchField\n"
            "(\n"
            "    const immersedBoundaryFvPatchField<Type>&,\n"
            "    const fvPatch& p,\n"
            "    const DimensionedField<Type, volMesh>& iF,\n"
            "    const fvPatchFieldMapper& mapper\n"
            ")\n"
        )   << "\n    patch type '" << p.type()
            << "' not constraint type '" << typeName << "'"
            << "\n    for patch " << p.name()
            << " of field " << this->dimensionedInternalField().name()
            << " in file " << this->dimensionedInternalField().objectPath()
            << exit(FatalIOError);
    }
}


template<class Type>
immersedBoundaryFvPatchField<Type>::immersedBoundaryFvPatchField
(
    const immersedBoundaryFvPatchField<Type>& ptf
)
:
    fvPatchField<Type>(ptf),
    ibPatch_(ptf.ibPatch()),
    mesh_(ptf.patch().boundaryMesh().mesh()),
    refValue_(ptf.refValue()),
    refGrad_(ptf.refGrad()),
    fixesValue_(ptf.fixesValue()),
    setDeadCellValue_(ptf.setDeadCellValue_),
    deadCellValue_(ptf.deadCellValue_),
    ibUpdateTimeIndex_(-1),
    ibMotionIndex_(-1),
    ibValue_(),
    ibGrad_(),
    ibSurfaceDensity_(),
    ibSurfaceDensityValid_(false)
{}


template<class Type>
immersedBoundaryFvPatchField<Type>::immersedBoundaryFvPatchField
(
    const immersedBoundaryFvPatchField<Type>& ptf,
    const DimensionedField<Type, volMesh>& iF
)
:
    fvPatchField<Type>(ptf, iF),
    ibPatch_(ptf.ibPatch()),
    mesh_(ptf.patch().boundaryMesh().mesh()),
    refValue_(ptf.refValue()),
    refGrad_(ptf.refGrad()),
    fixesValue_(ptf.fixesValue()),
    setDeadCellValue_(ptf.setDeadCellValue_),
    deadCellValue_(ptf.deadCellValue_),
    ibUpdateTimeIndex_(-1),
    ibMotionIndex_(-1),
    ibValue_(),
    ibGrad_(),
    ibSurfaceDensity_(),
    ibSurfaceDensityValid_(false)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
const Field<Type>& immersedBoundaryFvPatchField<Type>::ibValue() const
{
    // Note: on a moving mesh, the intersection has changed and
    // ibValue and ibGrad fields should be cleared and recalculated.
    // HJ, 17/Oct/2012
    if (this->motionUpdateRequired())
    {
        motionUpdate();
    }

    if (ibValue_.empty())
    {
        this->updateIbValues();
    }

    return ibValue_;
}


template<class Type>
const Field<Type>& immersedBoundaryFvPatchField<Type>::ibGrad() const
{
    // Note: on a moving mesh, the intersection has changed and
    // ibValue and ibGrad fields should be cleared and recalculated.
    // HJ, 17/Oct/2012
    if (this->motionUpdateRequired())
    {
        motionUpdate();
    }

    if (ibGrad_.empty())
    {
        this->updateIbValues();

    }

    return ibGrad_;
}


template<class Type>
tmp<Field<Type> > immersedBoundaryFvPatchField<Type>::ibCellValue() const
{
    // Collect IB cell values
    tmp<Field<Type> > tibcv
    (
        new Field<Type>
        (
            this->internalField(),
            ibPatch_.ibCells()
        )
    );

    return tibcv;
}


template<class Type>
tmp<Field<Type> >
immersedBoundaryFvPatchField<Type>::ibSamplingPointValue() const
{
    return ibPatch_.toSamplingPoints(this->internalField());
}


template<class Type>
tmp<Field<Type> > immersedBoundaryFvPatchField<Type>::triValue() const
{
    return ibPatch_.toTriFaces(this->ibValue());
}


template<class Type>
tmp<Field<Type> > immersedBoundaryFvPatchField<Type>::triGrad() const
{
    return ibPatch_.toTriFaces(this->ibGrad());
}


template<class Type>
void immersedBoundaryFvPatchField<Type>::updateCoeffs()
{
    const word& fieldName = this->dimensionedInternalField().name();
    const bool isAlphaField =
        fieldName == "alpha1" && mesh_.foundObject<volScalarField>("alpha1");

    // Dispatch phase-separated near-wall reconstruction for U and pd, and
    // recover static pressure p from reconstructed pd plus hydrostatic head.
    const bool phaseSeparatedPressure =
        !this->fixesValue()
     && fieldName == "pd"
     && mesh_.foundObject<volScalarField>("alpha1");
    const bool hydrostaticPressureFromPd =
        !this->fixesValue()
     && fieldName == "p"
     && mesh_.foundObject<volScalarField>("pd")
     && mesh_.foundObject<uniformDimensionedVectorField>("g");
    const bool phaseSeparatedVelocity =
        this->fixesValue()
     && fieldName == "U"
     && mesh_.foundObject<volScalarField>("alpha1");

    if (isAlphaField && mesh_.time().controlDict().lookupOrDefault<Switch>("ibConservativeAlphaTransport", true))
    {
        // Alpha is a transported volume fraction in all active cells, including
        // IB cells. Update surface traces without overwriting conserved cells.
        this->updateIbValues();
    }
    else if (phaseSeparatedVelocity)
    {
        this->imposePhaseSeparatedVelocityCondition();
    }
    else if (phaseSeparatedPressure)
    {
        this->imposePhaseSeparatedPressureCondition();
    }
    else if
    (
        hydrostaticPressureFromPd
     && this->reconstructHydrostaticPressureFromPd()
    )
    {
        // Static pressure p reconstructed from pd + rho*(g & x)
    }
    else if (this->fixesValue())
    {
        this->imposeDirichletCondition();
    }
    else
    {
        this->imposeNeumannCondition();
    }

    // Fix the value in dead cells
    if (setDeadCellValue_)
    {
        this->imposeDeadCondition();
    }

    fvPatchField<Type>::updateCoeffs();
}


template<class Type>
void immersedBoundaryFvPatchField<Type>::initEvaluate
(
    const Pstream::commsTypes
)
{
    this->updateCoeffs();
}


template<class Type>
void immersedBoundaryFvPatchField<Type>::evaluate
(
    const Pstream::commsTypes
)
{
    // Note
    // Since the boundary condition is performed by data fitting with the
    // internal field, fitting must be performed both on updateCoeffs
    // and on evaluate (internal field has changed in the meantime).
    // Bug fix, Zeljko Tukovic, 21/Jun/2012
//     this->updateCoeffs();

    fvPatchField<Type>::evaluate();
}


template<class Type>
void immersedBoundaryFvPatchField<Type>::manipulateMatrix
(
    fvMatrix<Type>& eqn
)
{
    const word& fieldName = this->dimensionedInternalField().name();

    this->initEvaluate();

    // Build matrix diagonal for cells where it is missing
    this->correctDiag(eqn);

    // For Neumann boundary condition, manipulate matrix off-diagonal
    if (!this->fixesValue())
    {
        this->correctOffDiag(eqn);
    }

    // Set values in IB cells
    Field<Type> polyPsi(eqn.psi(), ibPatch_.ibCells());
    eqn.setValues(ibPatch_.ibCells(), polyPsi);

    // Correct equation for dead cells
    Field<Type> deadCellsPsi
    (
        ibPatch_.deadCells().size(),
        deadCellValue_
    );
    eqn.setValues(ibPatch_.deadCells(), deadCellsPsi);

    // A moving immersed surface can temporarily cut a one-cell live-fluid
    // component away from the pressure reference.  correctOffDiag() then
    // removes the last cut-face coefficient and the pressure matrix acquires
    // a zero Cholesky pivot.  Audit the fully manipulated pcorr/pd matrix,
    // pin genuinely empty rows, and add a very small sign-preserving diagonal
    // shift to the remaining pressure rows.  The shift changes only the
    // arbitrary pressure gauge of an isolated Neumann component; it is many
    // orders below the physical matrix coefficients.
    if (fieldName == "pcorr" || fieldName == "pd")
    {
        scalarField& diag = eqn.diag();
        boolList constrained(diag.size(), false);

        const labelList& ibCells = ibPatch_.ibCells();
        forAll(ibCells, cellI)
        {
            constrained[ibCells[cellI]] = true;
        }

        const labelList& deadCells = ibPatch_.deadCells();
        forAll(deadCells, cellI)
        {
            constrained[deadCells[cellI]] = true;
        }

        const scalar globalDiagScale = max(gMax(mag(diag)), scalar(1));
        const scalar absolutePivotFloor = max
        (
            pressurePivotFloor_()*globalDiagScale,
            VSMALL
        );

        labelList invalidPivotCells(diag.size(), -1);
        scalarField invalidPivotDiagonals(diag.size(), 0.0);
        label nInvalidLocal = 0;

        forAll(diag, cellI)
        {
            const scalar magDiag = mag(diag[cellI]);
            if
            (
                !
                (
                    magDiag >= absolutePivotFloor
                 && magDiag < GREAT
                )
            )
            {
                invalidPivotCells[nInvalidLocal] = cellI;
                invalidPivotDiagonals[nInvalidLocal] = diag[cellI];
                ++nInvalidLocal;
                constrained[cellI] = true;
            }
        }

        invalidPivotCells.setSize(nInvalidLocal);
        invalidPivotDiagonals.setSize(nInvalidLocal);

        if (nInvalidLocal)
        {
            Field<Type> pinnedValues(eqn.psi(), invalidPivotCells);
            eqn.setValues(invalidPivotCells, pinnedValues);

            if (pressureMatrixReport_())
            {
                forAll(invalidPivotCells, badI)
                {
                    const label cellI = invalidPivotCells[badI];
                    WarningIn
                    (
                        "immersedBoundaryFvPatchField<Type>::"
                        "manipulateMatrix(fvMatrix<Type>&)"
                    )   << "IB pressure matrix raw-pivot repair: field="
                        << fieldName << ", cell=" << cellI << ", C="
                        << mesh_.C()[cellI] << ", original diagonal="
                        << invalidPivotDiagonals[badI]
                        << ", relative floor=" << pressurePivotFloor_()
                        << endl;
                }
            }
        }

        const scalar diagonalShift = max
        (
            pressureDiagRegularisation_()*globalDiagScale,
            VSMALL
        );
        label nRegularisedLocal = 0;

        forAll(diag, cellI)
        {
            if (!constrained[cellI])
            {
                diag[cellI] += (diag[cellI] >= 0 ? 1 : -1)*diagonalShift;
                ++nRegularisedLocal;
            }
        }

        // setValues() should leave every pinned row with a unit diagonal.
        // Audit every row once more (including the original IB/dead rows),
        // since a zero in any of them is enough for even a diagonal
        // preconditioner to trap before the linear iteration begins.
        label nPostRepairLocal = 0;
        forAll(diag, cellI)
        {
            const scalar magDiag = mag(diag[cellI]);
            if
            (
                !
                (
                    magDiag >= absolutePivotFloor
                 && magDiag < GREAT
                )
            )
            {
                diag[cellI] = globalDiagScale;
                eqn.source()[cellI] = globalDiagScale*eqn.psi()[cellI];
                ++nPostRepairLocal;
            }
        }

        label nInvalidGlobal = nInvalidLocal;
        label nRegularisedGlobal = nRegularisedLocal;
        label nPostRepairGlobal = nPostRepairLocal;
        reduce(nInvalidGlobal, sumOp<label>());
        reduce(nRegularisedGlobal, sumOp<label>());
        reduce(nPostRepairGlobal, sumOp<label>());

        // The same intentionally pinned cut rows can persist for many
        // pressure corrections.  Report only when their count changes unless
        // the explicit diagnostic switch requests every matrix.
        static label lastReportedInvalidGlobal = -1;
        const bool guardStateChanged =
            nInvalidGlobal != lastReportedInvalidGlobal;

        if
        (
            Pstream::master()
         && (pressureMatrixReport_() || guardStateChanged)
        )
        {
            InfoIn
            (
                "immersedBoundaryFvPatchField<Type>::"
                "manipulateMatrix(fvMatrix<Type>&)"
            )   << "IB pressure matrix guard: field=" << fieldName
                << ", pinned raw pivots=" << nInvalidGlobal
                << ", post-repair diagonal fixes=" << nPostRepairGlobal
                << ", regularised rows=" << nRegularisedGlobal
                << ", diagonal scale=" << globalDiagScale
                << ", relative shift=" << pressureDiagRegularisation_()
                << endl;
        }

        if (Pstream::master())
        {
            lastReportedInvalidGlobal = nInvalidGlobal;
        }
    }

    fvPatchField<Type>::manipulateMatrix(eqn);
}


template<class Type>
void immersedBoundaryFvPatchField<Type>::write(Ostream& os) const
{
    fvPatchField<Type>::write(os);
    refValue_.writeEntry("refValue", os);
    refGrad_.writeEntry("refGradient", os);
    os.writeKeyword("fixesValue") << fixesValue_ << token::END_STATEMENT << nl;
    os.writeKeyword("setDeadCellValue")
        << setDeadCellValue_ << token::END_STATEMENT << nl;
    os.writeKeyword("deadCellValue")
        << deadCellValue_ << token::END_STATEMENT << nl;

    this->writeEntry("value", os);

    // Write immersed boundary data as a vtk file
    autoPtr<surfaceWriter<Type> > writerPtr =
        surfaceWriter<Type>::New("vtk");

    const triSurface& ts = ibPatch_.ibMesh();

    // Make a face list for writing
    faceList f(ts.size());
    forAll (ts, faceI)
    {
        f[faceI] = ts[faceI].triFaceFace();
    }

    writerPtr->write
    (
        this->dimensionedInternalField().path(),
        ibPatch_.name(),
        ts.points(),
        f,
        this->dimensionedInternalField().name(),
        this->triValue()()
    );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
