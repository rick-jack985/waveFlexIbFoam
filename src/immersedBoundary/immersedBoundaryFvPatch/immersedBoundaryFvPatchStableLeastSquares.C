/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     4.0
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
License
    This file is part of waveFlexIbFoam.

    waveFlexIbFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    waveFlexIbFoam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with waveFlexIbFoam.  If not, see <http://www.gnu.org/licenses/>.

Description
    Conditioned live-fluid least-squares boundary reconstruction (StableLS)
    with SVD conditioning checks and bounded fallback for moving immersed
    boundaries.

Author
    Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University (2026).

\*---------------------------------------------------------------------------*/

#include "immersedBoundaryFvPatch.H"
#include "fvMesh.H"
#include "volFields.H"
#include "SVD.H"
#include "DynamicList.H"

namespace Foam
{
namespace
{

label stableLsCoefficientCount
(
    const bool neumann,
    const label order,
    const bool is3D
)
{
    if (order == 1)
    {
        return (neumann ? 1 : 0) + (is3D ? 3 : 2);
    }

    return (neumann ? 1 : 0) + (is3D ? 9 : 5);
}


void fillStableLsRow
(
    scalar* row,
    const vector& q,
    const bool neumann,
    const label order,
    const bool is3D
)
{
    label coeff = 0;
    if (neumann)
    {
        row[coeff++] = 1;
    }

    row[coeff++] = q.x();
    row[coeff++] = q.y();

    if (order == 2)
    {
        row[coeff++] = q.x()*q.y();
        row[coeff++] = sqr(q.x());
        row[coeff++] = sqr(q.y());

        if (is3D)
        {
            row[coeff++] = q.z();
            row[coeff++] = q.x()*q.z();
            row[coeff++] = q.y()*q.z();
            row[coeff++] = sqr(q.z());
        }
    }
    else if (is3D)
    {
        row[coeff++] = q.z();
    }
}


// Assemble an SVD-checked polynomial least-squares reconstruction operator
// over live-fluid donors, returning NULL if rank or conditioning requires
// order reduction.
scalarRectangularMatrix* makeStableLsOperator
(
    const vectorField& donorPoints,
    const point& ibPoint,
    const vector& ibNormal,
    const scalar scale,
    const bool neumann,
    const label order,
    const bool is3D,
    const scalar maxCondition
)
{
    const label nDonors = donorPoints.size();
    const label nSources = nDonors + (neumann ? 1 : 0);
    const label nCoeffs = stableLsCoefficientCount(neumann, order, is3D);

    if (nSources < nCoeffs || scale <= SMALL)
    {
        return NULL;
    }

    scalarRectangularMatrix design(nSources, nCoeffs, 0);
    scalarField rowWeights(nSources, 1);

    forAll(donorPoints, donorI)
    {
        const vector q = (donorPoints[donorI] - ibPoint)/scale;
        fillStableLsRow(design[donorI], q, neumann, order, is3D);
        rowWeights[donorI] = 1/(0.25 + mag(q));
    }

    if (neumann)
    {
        const label wallRow = nSources - 1;
        design[wallRow][1] = -ibNormal.x();
        design[wallRow][2] = -ibNormal.y();

        if (is3D)
        {
            const label zCoeff = order == 2 ? 6 : 3;
            design[wallRow][zCoeff] = -ibNormal.z();
        }

        rowWeights[wallRow] = max(Foam::sqrt(scalar(nDonors)), scalar(1));
    }

    for (label rowI = 0; rowI < design.n(); ++rowI)
    {
        for (label coeffI = 0; coeffI < design.m(); ++coeffI)
        {
            design[rowI][coeffI] *= rowWeights[rowI];
        }
    }

    const scalar minCondition = 1/max(maxCondition, scalar(10));
    SVD svd(design, minCondition);

    if (svd.nZeros())
    {
        return NULL;
    }

    scalar maxSingular = 0;
    scalar minSingular = GREAT;
    forAll(svd.S(), singularI)
    {
        const scalar singular = mag(svd.S()[singularI]);
        maxSingular = max(maxSingular, singular);
        if (singular > VSMALL)
        {
            minSingular = min(minSingular, singular);
        }
    }

    if
    (
        minSingular == GREAT
     || maxSingular/(minSingular + VSMALL) > maxCondition
    )
    {
        return NULL;
    }

    scalarRectangularMatrix* result =
        new scalarRectangularMatrix(svd.VSinvUt());

    for (label coeffI = 0; coeffI < result->n(); ++coeffI)
    {
        for (label sourceI = 0; sourceI < result->m(); ++sourceI)
        {
            (*result)[coeffI][sourceI] *= rowWeights[sourceI];
        }
    }

    return result;
}

} // End anonymous namespace
} // End namespace Foam


void Foam::immersedBoundaryFvPatch::makeStableLsDonors() const
{
    if
    (
        stableLsCellCellsPtr_
     || stableLsCellProcCellsPtr_
     || stableLsScalesPtr_
    )
    {
        FatalErrorIn("immersedBoundaryFvPatch::makeStableLsDonors() const")
            << "stable LS donor addressing already exists"
            << abort(FatalError);
    }

    const labelList& ibc = ibCells();
    const labelListList& allCellCells = ibCellCells();
    const List<List<labelPair> >& allProcCells = ibCellProcCells();
    const scalarField& localGamma = gamma().internalField();
    const scalarListList& remoteGamma = ibProcGamma();
    const vectorField& C = mesh_.cellCentres();
    const vectorListList& procC = ibProcCentres();
    const vectorField& ibp = ibPoints();

    stableLsCellCellsPtr_ = new labelListList(ibc.size());
    stableLsCellProcCellsPtr_ = new List<List<labelPair> >(ibc.size());
    stableLsScalesPtr_ = new scalarField(ibc.size(), 0);

    labelListList& liveCells = *stableLsCellCellsPtr_;
    List<List<labelPair> >& liveProcCells = *stableLsCellProcCellsPtr_;
    scalarField& scales = *stableLsScalesPtr_;

    forAll(ibc, cellI)
    {
        DynamicList<label> localDonors(allCellCells[cellI].size());
        DynamicList<labelPair> remoteDonors(allProcCells[cellI].size());
        scalar localScale = 0;

        forAll(allCellCells[cellI], donorI)
        {
            const label donorCell = allCellCells[cellI][donorI];
            if (localGamma[donorCell] > SMALL)
            {
                localDonors.append(donorCell);
                localScale = max(localScale, mag(C[donorCell] - ibp[cellI]));
            }
        }

        forAll(allProcCells[cellI], donorI)
        {
            const label procI = allProcCells[cellI][donorI].first();
            const label procCellI = allProcCells[cellI][donorI].second();
            if (remoteGamma[procI][procCellI] > SMALL)
            {
                remoteDonors.append(allProcCells[cellI][donorI]);
                localScale = max
                (
                    localScale,
                    mag(procC[procI][procCellI] - ibp[cellI])
                );
            }
        }

        liveCells[cellI] = labelList(localDonors.shrink());
        liveProcCells[cellI] = List<labelPair>(remoteDonors.shrink());
        scales[cellI] = max(localScale, ROOTVSMALL);
    }
}


void Foam::immersedBoundaryFvPatch::makeStableLsDirichletMatrices() const
{
    if (stableLsDirichletMatricesPtr_ || stableLsDirichletOrdersPtr_)
    {
        FatalErrorIn
        (
            "immersedBoundaryFvPatch::makeStableLsDirichletMatrices() const"
        )   << "stable Dirichlet LS data already exists" << abort(FatalError);
    }

    const labelList& ibc = ibCells();
    const labelListList& localCells = stableLsCellCells();
    const List<List<labelPair> >& procCells = stableLsCellProcCells();
    const scalarField& scales = stableLsScales();
    const vectorField& C = mesh_.cellCentres();
    const vectorListList& procC = ibProcCentres();
    const vectorField& ibp = ibPoints();
    const bool is3D = mesh_.nGeometricD() == 3;

    stableLsDirichletMatricesPtr_ =
        new PtrList<scalarRectangularMatrix>(ibc.size());
    stableLsDirichletOrdersPtr_ = new labelList(ibc.size(), 0);
    PtrList<scalarRectangularMatrix>& matrices =
        *stableLsDirichletMatricesPtr_;
    labelList& orders = *stableLsDirichletOrdersPtr_;

    forAll(ibc, cellI)
    {
        vectorField donorPoints
        (
            localCells[cellI].size() + procCells[cellI].size(),
            vector::zero
        );
        label donorI = 0;
        forAll(localCells[cellI], localI)
        {
            donorPoints[donorI++] = C[localCells[cellI][localI]];
        }
        forAll(procCells[cellI], procI)
        {
            const labelPair& donor = procCells[cellI][procI];
            donorPoints[donorI++] = procC[donor.first()][donor.second()];
        }

        scalarRectangularMatrix* op = makeStableLsOperator
        (
            donorPoints, ibp[cellI], vector::zero, scales[cellI],
            false, 2, is3D, stableLsMaxCondition_()
        );

        if (op)
        {
            orders[cellI] = 2;
            matrices.set(cellI, op);
        }
        else
        {
            op = makeStableLsOperator
            (
                donorPoints, ibp[cellI], vector::zero, scales[cellI],
                false, 1, is3D, stableLsMaxCondition_()
            );
            if (op)
            {
                orders[cellI] = 1;
                matrices.set(cellI, op);
            }
            else
            {
                matrices.set(cellI, new scalarRectangularMatrix(0, 0));
            }
        }
    }
}


void Foam::immersedBoundaryFvPatch::makeStableLsNeumannMatrices() const
{
    if (stableLsNeumannMatricesPtr_ || stableLsNeumannOrdersPtr_)
    {
        FatalErrorIn
        (
            "immersedBoundaryFvPatch::makeStableLsNeumannMatrices() const"
        )   << "stable Neumann LS data already exists" << abort(FatalError);
    }

    const labelList& ibc = ibCells();
    const labelListList& localCells = stableLsCellCells();
    const List<List<labelPair> >& procCells = stableLsCellProcCells();
    const scalarField& scales = stableLsScales();
    const vectorField& C = mesh_.cellCentres();
    const vectorListList& procC = ibProcCentres();
    const vectorField& ibp = ibPoints();
    const vectorField& ibn = ibNormals();
    const bool is3D = mesh_.nGeometricD() == 3;

    stableLsNeumannMatricesPtr_ =
        new PtrList<scalarRectangularMatrix>(ibc.size());
    stableLsNeumannOrdersPtr_ = new labelList(ibc.size(), 0);
    PtrList<scalarRectangularMatrix>& matrices =
        *stableLsNeumannMatricesPtr_;
    labelList& orders = *stableLsNeumannOrdersPtr_;

    label nQuadratic = 0;
    label nLinear = 0;
    label nZeroOrder = 0;

    forAll(ibc, cellI)
    {
        vectorField donorPoints
        (
            localCells[cellI].size() + procCells[cellI].size(),
            vector::zero
        );
        label donorI = 0;
        forAll(localCells[cellI], localI)
        {
            donorPoints[donorI++] = C[localCells[cellI][localI]];
        }
        forAll(procCells[cellI], procI)
        {
            const labelPair& donor = procCells[cellI][procI];
            donorPoints[donorI++] = procC[donor.first()][donor.second()];
        }

        scalarRectangularMatrix* op = makeStableLsOperator
        (
            donorPoints, ibp[cellI], ibn[cellI], scales[cellI],
            true, 2, is3D, stableLsMaxCondition_()
        );

        if (op)
        {
            orders[cellI] = 2;
            matrices.set(cellI, op);
            nQuadratic++;
        }
        else
        {
            op = makeStableLsOperator
            (
                donorPoints, ibp[cellI], ibn[cellI], scales[cellI],
                true, 1, is3D, stableLsMaxCondition_()
            );
            if (op)
            {
                orders[cellI] = 1;
                matrices.set(cellI, op);
                nLinear++;
            }
            else
            {
                matrices.set(cellI, new scalarRectangularMatrix(0, 0));
                nZeroOrder++;

                WarningIn
                (
                    "immersedBoundaryFvPatch::"
                    "makeStableLsNeumannMatrices() const"
                )   << "using zero-order live-fluid fallback for IB cell "
                    << ibc[cellI]
                    << ": centre = " << C[ibc[cellI]]
                    << ", boundary point = " << ibp[cellI]
                    << ", normal = " << ibn[cellI]
                    << ", local live donors = "
                    << localCells[cellI].size()
                    << ", remote live donors = "
                    << procCells[cellI].size()
                    << endl;
            }
        }
    }

    reduce(nQuadratic, sumOp<label>());
    reduce(nLinear, sumOp<label>());
    reduce(nZeroOrder, sumOp<label>());

    if (Pstream::master())
    {
        InfoIn
        (
            "immersedBoundaryFvPatch::"
            "makeStableLsNeumannMatrices() const"
        )   << "generic/live Neumann stencils: quadratic = "
            << nQuadratic << ", linear = " << nLinear
            << ", zero-order fallback = " << nZeroOrder << endl;
    }
}


const Foam::labelListList&
Foam::immersedBoundaryFvPatch::stableLsCellCells() const
{
    if (!stableLsCellCellsPtr_)
    {
        makeStableLsDonors();
    }
    return *stableLsCellCellsPtr_;
}


const Foam::List<Foam::List<Foam::labelPair> >&
Foam::immersedBoundaryFvPatch::stableLsCellProcCells() const
{
    if (!stableLsCellProcCellsPtr_)
    {
        makeStableLsDonors();
    }
    return *stableLsCellProcCellsPtr_;
}


const Foam::scalarField&
Foam::immersedBoundaryFvPatch::stableLsScales() const
{
    if (!stableLsScalesPtr_)
    {
        makeStableLsDonors();
    }
    return *stableLsScalesPtr_;
}


const Foam::PtrList<Foam::scalarRectangularMatrix>&
Foam::immersedBoundaryFvPatch::stableLsDirichletMatrices() const
{
    if (!stableLsDirichletMatricesPtr_)
    {
        makeStableLsDirichletMatrices();
    }
    return *stableLsDirichletMatricesPtr_;
}


const Foam::labelList&
Foam::immersedBoundaryFvPatch::stableLsDirichletOrders() const
{
    if (!stableLsDirichletOrdersPtr_)
    {
        makeStableLsDirichletMatrices();
    }
    return *stableLsDirichletOrdersPtr_;
}


const Foam::PtrList<Foam::scalarRectangularMatrix>&
Foam::immersedBoundaryFvPatch::stableLsNeumannMatrices() const
{
    if (!stableLsNeumannMatricesPtr_)
    {
        makeStableLsNeumannMatrices();
    }
    return *stableLsNeumannMatricesPtr_;
}


const Foam::labelList&
Foam::immersedBoundaryFvPatch::stableLsNeumannOrders() const
{
    if (!stableLsNeumannOrdersPtr_)
    {
        makeStableLsNeumannMatrices();
    }
    return *stableLsNeumannOrdersPtr_;
}

// ************************************************************************* //
