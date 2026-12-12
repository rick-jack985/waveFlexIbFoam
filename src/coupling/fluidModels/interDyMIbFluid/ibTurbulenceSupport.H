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
    Moving-wall immersed-boundary turbulence cache and wall-distance synchronization helpers.

Author
    Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University (2026).

\*---------------------------------------------------------------------------*/

// Moving-wall immersed-boundary turbulence cache remap and fresh-cell seeding.
#ifndef ibTurbulenceSupport_H
#define ibTurbulenceSupport_H

#include <map>
#include <cstdlib>
#include <string>
#include "immersedBoundaryFvPatch.H"
#include "immersedBoundaryWallFunctionFvPatchFields.H"
#include "twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField.H"

namespace Foam
{
namespace ibTurbulence
{

struct IbWfSnapshot
{
    labelList ibc;
    scalarField uTan; vectorField uTau; boolList uMask; bool hasU;
    List<scalarField> sVal; List<boolList> sMask; List<word> sName;
    IbWfSnapshot() : hasU(false) {}
};

template<class T>
inline void ibRemap(const labelList& oldIbc, const labelList& newIbc, const UList<T>& oldV, Field<T>& newV, const T& def)
{
    std::map<label, label> pos;
    forAll (oldIbc, i) pos[oldIbc[i]] = i;
    newV.setSize(newIbc.size());
    forAll (newIbc, i)
    {
        std::map<label, label>::const_iterator it = pos.find(newIbc[i]);
        newV[i] = (it != pos.end() && it->second < oldV.size()) ? oldV[it->second] : def;
    }
}

inline void ibRemapMask(const labelList& oldIbc, const labelList& newIbc, const boolList& oldM, boolList& newM)
{
    std::map<label, label> pos;
    forAll (oldIbc, i) pos[oldIbc[i]] = i;
    newM.setSize(newIbc.size());
    forAll (newIbc, i)
    {
        std::map<label, label>::const_iterator it = pos.find(newIbc[i]);
        newM[i] = (it != pos.end() && it->second < oldM.size()) ? bool(oldM[it->second]) : false;
    }
}

typedef incompressible::RASModels::twoPhaseImmersedBoundaryVelocityWallFunctionFvPatchVectorField UWF;
typedef incompressible::RASModels::immersedBoundaryWallFunctionFvPatchScalarField SWF;

inline void ibWfTake(const fvMesh& mesh, const volVectorField& U, IbWfSnapshot& snap, label& patchOut)
{
    patchOut = -1;
    forAll (mesh.boundary(), patchI)
    {
        if (!isA<immersedBoundaryFvPatch>(mesh.boundary()[patchI])) continue;
        patchOut = patchI;
        const immersedBoundaryFvPatch& ibp = refCast<const immersedBoundaryFvPatch>(mesh.boundary()[patchI]);
        snap.ibc = ibp.ibCells();
        const fvPatchVectorField& Up = U.boundaryField()[patchI];
        if (isA<UWF>(Up))
        {
            const UWF& uw = refCast<const UWF>(Up);
            snap.uTan = uw.wallTangentialValue();
            snap.uTau = uw.tauWall();
            snap.uMask = uw.wallMask();
            snap.hasU = true;
        }
        const char* names[] = {"k", "nut", "omega"};
        for (int n = 0; n < 3; ++n)
        {
            if (!mesh.foundObject<volScalarField>(names[n])) continue;
            const fvPatchScalarField& pf = mesh.lookupObject<volScalarField>(names[n]).boundaryField()[patchI];
            if (!isA<SWF>(pf)) continue;
            const SWF& wf = refCast<const SWF>(pf);
            const label k = snap.sName.size();
            snap.sName.setSize(k+1); snap.sVal.setSize(k+1); snap.sMask.setSize(k+1);
            snap.sName[k] = names[n]; snap.sVal[k] = wf.wallValue(); snap.sMask[k] = wf.wallMask();
        }
        break;
    }
}

inline void ibWfRestore(const fvMesh& mesh, const volVectorField& U, const IbWfSnapshot& snap, const label patchI)
{
    if (patchI < 0) return;
    const immersedBoundaryFvPatch& ibp = refCast<const immersedBoundaryFvPatch>(mesh.boundary()[patchI]);
    const labelList& newIbc = ibp.ibCells();
    label nKept = 0;
    {
        std::map<label, label> pos; forAll (snap.ibc, i) pos[snap.ibc[i]] = i;
        forAll (newIbc, i) if (pos.count(newIbc[i])) nKept++;
    }
    if (snap.hasU)
    {
        const UWF& uw = refCast<const UWF>(U.boundaryField()[patchI]);
        if (snap.uTan.size() == snap.ibc.size() && snap.uMask.size() == snap.ibc.size())
        {
            scalarField t; ibRemap(snap.ibc, newIbc, snap.uTan, t, scalar(0));
            vectorField tw; ibRemap(snap.ibc, newIbc, snap.uTau, tw, vector::zero);
            boolList m; ibRemapMask(snap.ibc, newIbc, snap.uMask, m);
            uw.wallTangentialValue() = t;
            if (snap.uTau.size() == snap.ibc.size()) uw.tauWall() = tw;
            uw.wallMask() = m;
        }
        else
        {
            uw.clearWallFunctionTrialState();
        }
    }
    forAll (snap.sName, k)
    {
        const fvPatchScalarField& pf = mesh.lookupObject<volScalarField>(snap.sName[k]).boundaryField()[patchI];
        const SWF& wf = refCast<const SWF>(pf);
        if (snap.sVal[k].size() == snap.ibc.size() && snap.sMask[k].size() == snap.ibc.size())
        {
            scalarField v; ibRemap(snap.ibc, newIbc, snap.sVal[k], v, scalar(0));
            boolList m; ibRemapMask(snap.ibc, newIbc, snap.sMask[k], m);
            wf.wallValue() = v;
            wf.wallMask() = m;
        }
        else
        {
            wf.wallValue().clear();
            wf.wallMask().clear();
        }
    }
    label nNew = newIbc.size() - nKept;
    reduce(nKept, sumOp<label>()); reduce(nNew, sumOp<label>());
    Info<< "IB_WF_REMAP kept=" << nKept << " newIbCells=" << nNew
        << " fields=" << snap.sName.size() + (snap.hasU ? 1 : 0) << endl;
}

template<class Type>
inline void ibFreshFill
(
    GeometricField<Type, fvPatchField, volMesh>& f,
    const labelList& fresh,
    const labelListList& stencil,
    const List<scalarField>& weights,
    const bool oldTimeToo
)
{
    Field<Type>& fi = f.internalField();
    Field<Type> cur(fresh.size(), pTraits<Type>::zero);
    forAll (fresh, k)
    {
        if (stencil[k].empty()) {cur[k] = fi[fresh[k]]; continue;}
        Type s = pTraits<Type>::zero;
        forAll (stencil[k], j) s += weights[k][j]*fi[stencil[k][j]];
        cur[k] = s;
    }
    forAll (fresh, k) fi[fresh[k]] = cur[k];
    if (oldTimeToo && f.nOldTimes())
    {
        Field<Type>& fo = f.oldTime().internalField();
        forAll (fresh, k)
        {
            if (stencil[k].empty()) continue;
            Type s = pTraits<Type>::zero;
            forAll (stencil[k], j) s += weights[k][j]*fo[stencil[k][j]];
            fo[fresh[k]] = s;
        }
    }
}

// Fill k, omega, nut in newly live cells.  prevLive is per-model state.
inline void ibFreshTurb(const fvMesh& mesh, boolList& prevLive, const bool meshChanged)
{
    if (!(meshChanged || prevLive.empty())) return;
    if (!mesh.foundObject<volScalarField>("k")) return;
    boolList liveNow(mesh.nCells(), true);
    forAll (mesh.boundary(), patchI)
    {
        if (!isA<immersedBoundaryFvPatch>(mesh.boundary()[patchI])) continue;
        const scalarField& gExt = refCast<const immersedBoundaryFvPatch>
            (mesh.boundary()[patchI]).gammaExt().internalField();
        forAll (gExt, cellI) if (gExt[cellI] <= SMALL) liveNow[cellI] = false;
    }
    const bool enabled = !(std::getenv("IB_FRESH_CELLS") && std::string(std::getenv("IB_FRESH_CELLS")) == "0");
    label nFresh = 0, nNoDonor = 0;
    if (enabled && prevLive.size() == mesh.nCells())
    {
        DynamicList<label> freshList;
        forAll (liveNow, cellI) if (liveNow[cellI] && !prevLive[cellI]) freshList.append(cellI);
        const labelList fresh(freshList.shrink());
        nFresh = fresh.size();
        const labelListList& cellPoints = mesh.cellPoints();
        const labelListList& pointCells = mesh.pointCells();
        const vectorField& Cc = mesh.cellCentres();
        boolList donorOk(mesh.nCells(), false);
        forAll (liveNow, cellI) donorOk[cellI] = liveNow[cellI] && prevLive[cellI];
        labelListList stencil(fresh.size());
        List<scalarField> weights(fresh.size());
        forAll (fresh, k)
        {
            const label c0 = fresh[k];
            labelHashSet seen; seen.insert(c0);
            DynamicList<label> frontier; frontier.append(c0);
            DynamicList<label> donors;
            for (label row = 0; row < 3 && donors.empty(); ++row)
            {
                DynamicList<label> next;
                forAll (frontier, fI)
                {
                    const labelList& cp = cellPoints[frontier[fI]];
                    forAll (cp, pI)
                    {
                        const labelList& pc = pointCells[cp[pI]];
                        forAll (pc, j)
                        {
                            const label c = pc[j];
                            if (seen.found(c)) continue;
                            seen.insert(c);
                            next.append(c);
                            if (donorOk[c]) donors.append(c);
                        }
                    }
                }
                frontier.transfer(next);
            }
            stencil[k] = labelList(donors.shrink());
            scalarField w(stencil[k].size());
            scalar sw = 0;
            forAll (w, j) {w[j] = 1.0/(mag(Cc[stencil[k][j]] - Cc[c0]) + SMALL); sw += w[j];}
            if (sw > 0) w /= sw;
            weights[k] = w;
            if (stencil[k].empty()) nNoDonor++;
        }
        const char* turbNames[] = {"k", "omega", "nut"};
        for (int t = 0; t < 3; ++t)
        {
            if (mesh.foundObject<volScalarField>(turbNames[t]))
            {
                volScalarField& tf = const_cast<volScalarField&>(mesh.lookupObject<volScalarField>(turbNames[t]));
                ibFreshFill(tf, fresh, stencil, weights, true);
            }
        }
    }
    prevLive = liveNow;
    reduce(nFresh, sumOp<label>());
    reduce(nNoDonor, sumOp<label>());
    Info<< "IB_FRESH_CELLS(turb) filled=" << nFresh << " withoutDonor=" << nNoDonor
        << " enabled=" << enabled << endl;
}

} // namespace ibTurbulence
} // namespace Foam

#endif
