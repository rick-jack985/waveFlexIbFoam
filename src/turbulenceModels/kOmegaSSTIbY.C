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

#include "kOmegaSSTIbY.H"
#include "addToRunTimeSelectionTable.H"
#include "immersedBoundaryFvPatch.H"
#include "triSurfaceMesh.H"
#include "SubList.H"
#include "IPstream.H"
#include "OPstream.H"

#include "backwardsCompatibilityWallFunctions.H"
#include <map>
#include <chrono>
#include <cstdlib>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace incompressible
{
namespace RASModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(kOmegaSSTIbY, 0);
addToRunTimeSelectionTable(RASModel, kOmegaSSTIbY, dictionary);

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

tmp<volScalarField> kOmegaSSTIbY::F1(const volScalarField& CDkOmega) const
{
    volScalarField CDkOmegaPlus = max
    (
        CDkOmega,
        dimensionedScalar("1.0e-10", dimless/sqr(dimTime), 1.0e-10)
    );

    volScalarField arg1 = min
    (
        min
        (
            max
            (
                (scalar(1)/betaStar_)*sqrt(k_)/(omega_*y_),
                scalar(500)*nu()/(sqr(y_)*omega_)
            ),
            (4*alphaOmega2_)*k_/(CDkOmegaPlus*sqr(y_))
        ),
        scalar(10)
    );

    return tanh(pow4(arg1));
}


tmp<volScalarField> kOmegaSSTIbY::F2() const
{
    volScalarField arg2 = min
    (
        max
        (
            (scalar(2)/betaStar_)*sqrt(k_)/(omega_*y_),
            scalar(500)*nu()/(sqr(y_)*omega_)
        ),
        scalar(100)
    );

    return tanh(sqr(arg2));
}


tmp<volScalarField> kOmegaSSTIbY::F3() const
{
    tmp<volScalarField> arg3 = min
    (
        150*nu()/(omega_*sqr(y_)),
        scalar(10)
    );

    return 1 - tanh(pow4(arg3));
}


tmp<volScalarField> kOmegaSSTIbY::F23() const
{
    tmp<volScalarField> f23(F2());

    if (F3_)
    {
        f23() *= F3();
    }

    return f23;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

kOmegaSSTIbY::kOmegaSSTIbY
(
    const volVectorField& U,
    const surfaceScalarField& phi,
    transportModel& lamTransportModel
)
:
    RASModel(typeName, U, phi, lamTransportModel),

    alphaK1_
    (
        dimensionedScalar::lookupOrAddToDict
        (
            "alphaK1",
            coeffDict_,
            0.85
        )
    ),
    alphaK2_
    (
        dimensionedScalar::lookupOrAddToDict
        (
            "alphaK2",
            coeffDict_,
            1.0
        )
    ),
    alphaOmega1_
    (
        dimensionedScalar::lookupOrAddToDict
        (
            "alphaOmega1",
            coeffDict_,
            0.5
        )
    ),
    alphaOmega2_
    (
        dimensionedScalar::lookupOrAddToDict
        (
            "alphaOmega2",
            coeffDict_,
            0.856
        )
    ),
    gamma1_
    (
        dimensionedScalar::lookupOrAddToDict
        (
            "gamma1",
            coeffDict_,
            5.0/9.0
        )
    ),
    gamma2_
    (
        dimensionedScalar::lookupOrAddToDict
        (
            "gamma2",
            coeffDict_,
            0.44
        )
    ),
    beta1_
    (
        dimensionedScalar::lookupOrAddToDict
        (
            "beta1",
            coeffDict_,
            0.075
        )
    ),
    beta2_
    (
        dimensionedScalar::lookupOrAddToDict
        (
            "beta2",
            coeffDict_,
            0.0828
        )
    ),
    betaStar_
    (
        dimensionedScalar::lookupOrAddToDict
        (
            "betaStar",
            coeffDict_,
            0.09
        )
    ),
    a1_
    (
        dimensionedScalar::lookupOrAddToDict
        (
            "a1",
            coeffDict_,
            0.31
        )
    ),
    b1_
    (
        dimensionedScalar::lookupOrAddToDict
        (
            "b1",
            coeffDict_,
            1.0
        )
    ),
    c1_
    (
        dimensionedScalar::lookupOrAddToDict
        (
            "c1",
            coeffDict_,
            10.0
        )
    ),
    F3_
    (
        Switch::lookupOrAddToDict
        (
            "F3",
            coeffDict_,
            false
        )
    ),

    y_(mesh_),

    k_
    (
        IOobject
        (
            "k",
            runTime_.timeName(),
            U_.db(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        autoCreateK("k", mesh_, U_.db())
    ),
    omega_
    (
        IOobject
        (
            "omega",
            runTime_.timeName(),
            U_.db(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        autoCreateOmega("omega", mesh_, U_.db())
    ),
    nut_
    (
        IOobject
        (
            "nut",
            runTime_.timeName(),
            U_.db(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        autoCreateNut("nut", mesh_, U_.db())
    )
{
    bound(k_, k0_);
    bound(omega_, omega0_);

    nut_ =
    (
        a1_*k_/
        max
        (
            a1_*omega_,
            b1_*F23()*sqrt(2.0)*mag(symm(fvc::grad(U_)))
        )
    );
    nut_.correctBoundaryConditions();

    cacheOrRestoreBackgroundY(false);
    correctIbWallDistance();
    printCoeffs();
}



// Per-model state kept outside the class so that the class layout is unchanged.
//  - background wall distance (stock wallDist, depends on the background mesh
//    only) is cached and reused while the background mesh points are unchanged;
//  - the IB distance query is limited to the current background distance
//    (the result is only used when d < y), and cells whose lower bound on the
//    IB distance, reduced by the surface displacement since the last call,
//    still exceeds y are skipped (their y cannot change).
namespace
{
struct IbYState
{
    bool haveBg;
    pointField bgPoints;
    scalarField bgInternal;
    List<scalarField> bgBoundary;
    std::map<label, pointField> lastIbPoints;
    std::map<label, scalarField> dLower;
    std::map<label, boolList> dExact;
    IbYState() : haveBg(false) {}
};
std::map<const void*, IbYState>& ibYStates()
{
    static std::map<const void*, IbYState> s;
    return s;
}
// Nearest-surface queries are concentrated on the few ranks next to the body.
// Every rank holds the complete IB surface, so the queries can be redistributed
// evenly over all ranks and the hits sent back (IB_YWALL_DISTRIB=1 enables).
void distributedFindNearest
(
    const triSurfaceMesh& surf,
    const pointField& pts,
    const scalarField& rad,
    List<pointIndexHit>& hits
)
{
    const label nP = Pstream::nProcs();
    const label me = Pstream::myProcNo();
    static const bool tOn = std::getenv("IB_YWALL_TIMING") && std::string(std::getenv("IB_YWALL_TIMING")) == "1";
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now(), t1, t2, t3, t4;
    // contiguous split of the global query sequence by estimated cost
    // (cost grows with the search radius); keeps most queries local
    static const scalar wScale = std::getenv("IB_YWALL_WSCALE") ? std::atof(std::getenv("IB_YWALL_WSCALE")) : 0.01;
    scalarField w(pts.size());
    scalar wSum = 0;
    forAll (w, i) {w[i] = 1 + Foam::sqrt(rad[i])/wScale; wSum += w[i];}
    scalarField sums(nP, 0);
    sums[me] = wSum;
    Pstream::gatherList(sums);
    Pstream::scatterList(sums);
    scalar before = 0, total = 0;
    forAll (sums, k) {if (k < me) before += sums[k]; total += sums[k];}
    List<DynamicList<label> > sendIdx(nP);
    {
        scalar c = before;
        forAll (pts, i)
        {
            const scalar mid = c + 0.5*w[i];
            label dest = total > 0 ? label(mid/total*nP) : me;
            dest = min(nP - 1, max(label(0), dest));
            sendIdx[dest].append(i);
            c += w[i];
        }
    }
    for (label k = 0; k < nP; ++k)
    {
        if (k == me) continue;
        OPstream os(Pstream::blocking, k);
        os << pointField(pts, labelList(sendIdx[k])) << scalarField(rad, labelList(sendIdx[k]));
    }
    List<pointField> rPts(nP);
    List<scalarField> rRad(nP);
    rPts[me] = pointField(pts, labelList(sendIdx[me]));
    rRad[me] = scalarField(rad, labelList(sendIdx[me]));
    for (label k = 0; k < nP; ++k)
    {
        if (k == me) continue;
        IPstream is(Pstream::blocking, k);
        is >> rPts[k] >> rRad[k];
    }
    label nRecv = 0;
    forAll (rPts, k) nRecv += rPts[k].size();
    pointField allPts(nRecv);
    scalarField allRad(nRecv);
    {
        label i = 0;
        forAll (rPts, k) forAll (rPts[k], j) {allPts[i] = rPts[k][j]; allRad[i] = rRad[k][j]; ++i;}
    }
    t1 = std::chrono::steady_clock::now();
    List<pointIndexHit> allHits;
    surf.findNearest(allPts, allRad, allHits);
    t2 = std::chrono::steady_clock::now();
    {
        label i = 0;
        List<List<pointIndexHit> > back(nP);
        forAll (rPts, k)
        {
            back[k].setSize(rPts[k].size());
            forAll (back[k], j) back[k][j] = allHits[i++];
        }
        for (label k = 0; k < nP; ++k)
        {
            if (k == me) continue;
            OPstream os(Pstream::blocking, k);
            os << back[k];
        }
        hits.setSize(pts.size());
        forAll (back[me], j) hits[sendIdx[me][j]] = back[me][j];
        for (label k = 0; k < nP; ++k)
        {
            if (k == me) continue;
            IPstream is(Pstream::blocking, k);
            List<pointIndexHit> h(is);
            forAll (h, j) hits[sendIdx[k][j]] = h[j];
        }
    }
    t3 = std::chrono::steady_clock::now();
    if (tOn && (me == 0 || pts.size() > 50000))
    {
        Pout<< "IB_YWALL_TIMING nLocal=" << pts.size() << " nRecv=" << nRecv
            << " send=" << std::chrono::duration<double>(t1-t0).count()
            << " search=" << std::chrono::duration<double>(t2-t1).count()
            << " back=" << std::chrono::duration<double>(t3-t2).count() << endl;
    }
}

bool ibYEnv(const char* name)
{
    const char* v = std::getenv(name);
    return v && std::string(v) == "1";
}
}


void kOmegaSSTIbY::cacheOrRestoreBackgroundY(const bool recompute)
{
    IbYState& st = ibYStates()[this];
    const pointField& pts = mesh_.points();
    bool same = st.haveBg && st.bgPoints.size() == pts.size();
    if (same)
    {
        forAll (pts, pI)
        {
            if (pts[pI] != st.bgPoints[pI]) {same = false; break;}
        }
    }
    if (recompute && !same)
    {
        y_.correct();
    }
    if (!same)
    {
        st.haveBg = true;
        st.bgPoints = pts;
        st.bgInternal = y_.internalField();
        st.bgBoundary.setSize(y_.boundaryField().size());
        forAll (y_.boundaryField(), patchI)
        {
            st.bgBoundary[patchI] = y_.boundaryField()[patchI];
        }
        st.dLower.clear();
        st.dExact.clear();
        return;
    }
    if (recompute)
    {
        y_.internalField() = st.bgInternal;
        forAll (y_.boundaryField(), patchI)
        {
            y_.boundaryField()[patchI] == st.bgBoundary[patchI];
        }
    }
}


bool kOmegaSSTIbY::backgroundUnchanged() const
{
    const IbYState& st = ibYStates()[this];
    const pointField& pts = mesh_.points();
    if (!st.haveBg || st.bgPoints.size() != pts.size()) return false;
    forAll (pts, pI) if (pts[pI] != st.bgPoints[pI]) return false;
    return true;
}


bool kOmegaSSTIbY::ibSurfaceMoved() const
{
    const IbYState& st = ibYStates()[this];
    forAll (mesh_.boundary(), patchI)
    {
        if (!isA<immersedBoundaryFvPatch>(mesh_.boundary()[patchI])) continue;
        const pointField& p = refCast<const immersedBoundaryFvPatch>(mesh_.boundary()[patchI]).ibMesh().points();
        std::map<label, pointField>::const_iterator it = st.lastIbPoints.find(patchI);
        if (it == st.lastIbPoints.end() || it->second.size() != p.size()) return true;
        forAll (p, pI) if (p[pI] != it->second[pI]) return true;
    }
    return false;
}


void kOmegaSSTIbY::correctIbWallDistance()
{
    const pointField& C = mesh_.C().internalField();
    scalarField& y = y_.internalField();
    label nChanged = 0;
    scalar maxChange = 0;
    IbYState& st = ibYStates()[this];
    const bool verify = ibYEnv("IB_YWALL_VERIFY");
    label nQueried = 0;

    forAll (mesh_.boundary(), patchI)
    {
        if (!isA<immersedBoundaryFvPatch>(mesh_.boundary()[patchI]))
        {
            continue;
        }

        const triSurfaceMesh& ibMesh =
            refCast<const immersedBoundaryFvPatch>
            (
                mesh_.boundary()[patchI]
            ).ibMesh();

        const pointField& ibPts = ibMesh.points();
        scalar delta = GREAT;
        {
            std::map<label, pointField>::const_iterator it = st.lastIbPoints.find(patchI);
            if (it != st.lastIbPoints.end() && it->second.size() == ibPts.size())
            {
                delta = 0;
                forAll (ibPts, pI) delta = max(delta, mag(ibPts[pI] - it->second[pI]));
            }
        }
        scalarField& dLower = st.dLower[patchI];
        boolList& dExact = st.dExact[patchI];
        if (dLower.size() != C.size())
        {
            dLower.setSize(C.size());
            dLower = -GREAT;
        }
        if (dExact.size() != C.size())
        {
            dExact.setSize(C.size());
            dExact = false;
        }

        // y is the background distance here (restored or freshly computed)
        scalarField yIn;
        if (verify) yIn = y;

        DynamicList<label> query(C.size()/4 + 1);
        forAll (C, cellI)
        {
            if (dLower[cellI] - delta >= y[cellI])
            {
                dLower[cellI] -= delta;
                dExact[cellI] = false;
            }
            else
            {
                query.append(cellI);
            }
        }
        nQueried += query.size();

        // Query a little beyond y: a miss then proves d >= y + margin, so the
        // cell can be skipped until the surface has moved by margin.
        scalar margin = 0.01;
        {
            const char* m = std::getenv("IB_YWALL_MARGIN");
            if (m) margin = std::atof(m);
        }
        // Search radius: y + margin, or tighter when the exact distance of
        // the last call is known: the old nearest point lies on a triangle
        // that moved by at most delta, so a surface point within
        // dLast + delta exists and the nearest point is inside that sphere.
        // A miss of the tight query (round-off) is repeated with y + margin.
        pointField qPts(query.size());
        scalarField qRad(query.size());
        boolList tight(query.size(), false);
        forAll (query, qI)
        {
            const label cellI = query[qI];
            qPts[qI] = C[cellI];
            scalar r = y[cellI] + margin;
            if (dExact[cellI] && delta < GREAT)
            {
                const scalar rt = (dLower[cellI] + delta)*(1 + 1e-9) + 1e-12;
                if (rt < r) {r = rt; tight[qI] = true;}
            }
            qRad[qI] = sqr(r);
        }

        List<pointIndexHit> hits;
        // distributed search: exact, off by default unless IB_YWALL_DISTRIB=1
        if (Pstream::parRun() && std::getenv("IB_YWALL_DISTRIB") && std::string(std::getenv("IB_YWALL_DISTRIB")) == "1")
        {
            distributedFindNearest(ibMesh, qPts, qRad, hits);
        }
        else
        {
            ibMesh.findNearest(qPts, qRad, hits);
        }

        {
            DynamicList<label> retry;
            forAll (hits, qI)
            {
                if (!hits[qI].hit() && tight[qI]) retry.append(qI);
            }
            if (retry.size())
            {
                pointField rPts(retry.size());
                scalarField rRad(retry.size());
                forAll (retry, k)
                {
                    rPts[k] = qPts[retry[k]];
                    rRad[k] = sqr(y[query[retry[k]]] + margin);
                }
                List<pointIndexHit> rHits;
                ibMesh.findNearest(rPts, rRad, rHits);
                forAll (retry, k) hits[retry[k]] = rHits[k];
            }
        }

        forAll (hits, qI)
        {
            const label cellI = query[qI];
            if (hits[qI].hit())
            {
                const scalar d = mag(hits[qI].hitPoint() - C[cellI]);
                dLower[cellI] = d;
                dExact[cellI] = true;
                if (d < y[cellI])
                {
                    maxChange = max(maxChange, y[cellI] - d);
                    y[cellI] = max(d, SMALL);
                    nChanged++;
                }
            }
            else
            {
                // no surface point closer than y + margin
                dLower[cellI] = y[cellI] + margin;
                dExact[cellI] = false;
            }
        }

        if (verify)
        {
            // reference: the original unbounded query on every cell
            scalarField yRef(yIn);
            List<pointIndexHit> allHits;
            ibMesh.findNearest(C, scalarField(C.size(), sqr(GREAT)), allHits);
            forAll (allHits, cellI)
            {
                if (allHits[cellI].hit())
                {
                    const scalar d = mag(allHits[cellI].hitPoint() - C[cellI]);
                    if (d < yRef[cellI]) yRef[cellI] = max(d, SMALL);
                }
            }
            scalar maxDiff = max(mag(yRef - y));
            label nDiff = 0;
            forAll (y, cellI) if (yRef[cellI] != y[cellI]) nDiff++;
            reduce(maxDiff, maxOp<scalar>());
            reduce(nDiff, sumOp<label>());
            Info<< "IB_YWALL_VERIFY maxAbsDiff=" << maxDiff << " cellsDiffering=" << nDiff << endl;
        }

        st.lastIbPoints[patchI] = ibPts;
    }

    y_.correctBoundaryConditions();

    reduce(nChanged, sumOp<label>());
    reduce(maxChange, maxOp<scalar>());
    reduce(nQueried, sumOp<label>());
    Info<< "kOmegaSSTIbY: wall distance reduced by IB surface in "
        << nChanged << " cells, max reduction " << maxChange
        << " (queried " << nQueried << ")" << endl;
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

tmp<volSymmTensorField> kOmegaSSTIbY::R() const
{
    return tmp<volSymmTensorField>
    (
        new volSymmTensorField
        (
            IOobject
            (
                "R",
                runTime_.timeName(),
                U_.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            ((2.0/3.0)*I)*k_ - nut_*twoSymm(fvc::grad(U_)),
            k_.boundaryField().types()
        )
    );
}


tmp<volSymmTensorField> kOmegaSSTIbY::devReff() const
{
    return tmp<volSymmTensorField>
    (
        new volSymmTensorField
        (
            IOobject
            (
                "devRhoReff",
                runTime_.timeName(),
                U_.db(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            -nuEff()*dev(twoSymm(fvc::grad(U_)))
        )
    );
}


tmp<fvVectorMatrix> kOmegaSSTIbY::divDevReff() const
{
    return
    (
      - fvm::laplacian(nuEff(), U_)
      - fvc::div(nuEff()*dev(T(fvc::grad(U_))))
    );
}


bool kOmegaSSTIbY::read()
{
    if (RASModel::read())
    {
        alphaK1_.readIfPresent(coeffDict());
        alphaK2_.readIfPresent(coeffDict());
        alphaOmega1_.readIfPresent(coeffDict());
        alphaOmega2_.readIfPresent(coeffDict());
        gamma1_.readIfPresent(coeffDict());
        gamma2_.readIfPresent(coeffDict());
        beta1_.readIfPresent(coeffDict());
        beta2_.readIfPresent(coeffDict());
        betaStar_.readIfPresent(coeffDict());
        a1_.readIfPresent(coeffDict());
        b1_.readIfPresent(coeffDict());
        c1_.readIfPresent(coeffDict());
        F3_.readIfPresent("F3", coeffDict());

        return true;
    }
    else
    {
        return false;
    }
}


// Refresh immersed-boundary wall distance when the immersed surface moves and
// advance bounded k-omega SST transport on the active fluid domain.
void kOmegaSSTIbY::correct()
{
    // Bound in case of topological change
    // HJ, 22/Aug/2007
    // The IB surface can move while the background mesh stays fixed; treat
    // that like a mesh change here (same bounding and wall distance update).
    const bool ibMoved = ibSurfaceMoved();
    if (mesh_.changing() || ibMoved)
    {
        bound(k_, k0_);
        bound(omega_, omega0_);
    }

    RASModel::correct();

    if (!turbulence_)
    {
        return;
    }

    // Neither the background mesh nor the IB surface moved: y is unchanged
    // (it would be recomputed to identical values), so skip the update.
    if ((mesh_.changing() || ibMoved) && (ibMoved || !backgroundUnchanged()))
    {
        cacheOrRestoreBackgroundY(true);
        correctIbWallDistance();
    }

    const volScalarField S2(2*magSqr(symm(fvc::grad(U_))));
    volScalarField G("RASModel::G", nut_*S2);

    // Update omega and G at the wall
    omega_.boundaryField().updateCoeffs();

    const volScalarField CDkOmega
    (
        (2*alphaOmega2_)*(fvc::grad(k_) & fvc::grad(omega_))/omega_
    );

    const volScalarField F1(this->F1(CDkOmega));

    // Turbulent frequency equation
    fvScalarMatrix omegaEqn
    (
        fvm::ddt(omega_)
      + fvm::div(phi_, omega_)
      + fvm::SuSp(-fvc::div(phi_), omega_)
      - fvm::laplacian(DomegaEff(F1), omega_)
     ==
        gamma(F1)
       *min
        (
            S2,
            (c1_/a1_)*betaStar_*omega_*max(a1_*omega_, b1_*F23()*sqrt(S2))
        )
      - fvm::Sp(beta(F1)*omega_, omega_)
      - fvm::SuSp
        (
            (F1 - scalar(1))*CDkOmega/omega_,
            omega_
        )
    );

    omegaEqn.relax();

    // No longer needed: matrix completes at the point of solution
    // HJ, 17/Apr/2012
//     omegaEqn.completeAssembly();

    solve(omegaEqn);
    bound(omega_, omega0_);

    // Turbulent kinetic energy equation
    fvScalarMatrix kEqn
    (
        fvm::ddt(k_)
      + fvm::div(phi_, k_)
      + fvm::SuSp(-fvc::div(phi_), k_)
      - fvm::laplacian(DkEff(F1), k_)
     ==
        min(G, c1_*betaStar_*k_*omega_)
      - fvm::Sp(betaStar_*omega_, k_)
    );

    kEqn.relax();
    solve(kEqn);
    bound(k_, k0_);

    // Re-calculate viscosity
    // Fixed sqrt(2) error.  HJ, 10/Jun/2015
    nut_ = a1_*k_/max(a1_*omega_, b1_*F23()*sqrt(S2));
    nut_ = min(nut_, nuRatio()*nu());
    nut_.correctBoundaryConditions();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace RASModels
} // End namespace incompressible
} // End namespace Foam

// ************************************************************************* //
