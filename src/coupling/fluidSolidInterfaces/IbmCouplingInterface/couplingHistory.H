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
    Optional binary time-history writer for strongly coupled IB-FSI runs.
    Format (native endianness):
        char[8]  "WFIBCH01"
        int64    nValues            (3 x number of points or faces)
        records: float64 t, float64 values[nValues]   (x y z per item)

    NAME.geom holds one record (t = 0) with the reference coordinates of the
    items (solid interface face centres or IB surface vertices).

Author
    Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University (2026).

\*---------------------------------------------------------------------------*/

#ifndef couplingHistory_H
#define couplingHistory_H

#include "vectorField.H"
#include "error.H"
#include <fstream>
#include <vector>
#include <cstring>
#include <stdint.h>

namespace Foam
{
namespace fluidSolidIbInterfaces
{

class couplingHistoryWriter
{
    std::ofstream os_;
    int64_t nValues_;

public:

    couplingHistoryWriter
    (
        const fileName& name,
        const label nItems,
        const scalar restartTime = -1.0
    )
    :
        os_(),
        nValues_(3*nItems)
    {
        std::vector<double> retainedRecords;

        if (restartTime > SMALL)
        {
            std::ifstream is(name.c_str(), std::ios::binary | std::ios::ate);
            if (is.good())
            {
                const std::streamoff totalBytes = is.tellg();
                const std::streamoff headerBytes =
                    static_cast<std::streamoff>(8 + sizeof(int64_t));
                if (totalBytes >= headerBytes)
                {
                    is.seekg(0, std::ios::beg);
                    char magic[8] = {0};
                    int64_t existingValues = 0;
                    is.read(magic, 8);
                    is.read
                    (
                        reinterpret_cast<char*>(&existingValues),
                        sizeof(int64_t)
                    );
                    if
                    (
                        is.good()
                     && std::memcmp(magic, "WFIBCH01", 8) == 0
                     && existingValues == nValues_
                    )
                    {
                        const size_t recFloats =
                            static_cast<size_t>(1 + nValues_);
                        const std::streamoff recBytes =
                            static_cast<std::streamoff>
                            (
                                recFloats*sizeof(double)
                            );
                        const std::streamoff nRecs =
                            (totalBytes - headerBytes)/recBytes;

                        std::vector<double> rec(recFloats);
                        for (std::streamoff r = 0; r < nRecs; ++r)
                        {
                            is.read
                            (
                                reinterpret_cast<char*>(rec.data()),
                                recBytes
                            );
                            if (!is.good())
                            {
                                break;
                            }
                            if (rec[0] <= static_cast<double>(restartTime) + 1e-12)
                            {
                                retainedRecords.insert
                                (
                                    retainedRecords.end(),
                                    rec.begin(),
                                    rec.end()
                                );
                            }
                        }
                    }
                }
            }
        }

        os_.open(name.c_str(), std::ios::binary | std::ios::trunc);
        if (!os_.good())
        {
            FatalErrorIn("couplingHistoryWriter")
                << "Cannot open " << name << abort(FatalError);
        }
        os_.write("WFIBCH01", 8);
        os_.write(reinterpret_cast<const char*>(&nValues_), sizeof(int64_t));
        if (!retainedRecords.empty())
        {
            os_.write
            (
                reinterpret_cast<const char*>(retainedRecords.data()),
                retainedRecords.size()*sizeof(double)
            );
        }
        os_.flush();
    }

    void write(const scalar t, const vectorField& v)
    {
        if (3*v.size() != nValues_)
        {
            FatalErrorIn("couplingHistoryWriter::write")
                << "Record size " << v.size() << " differs from header "
                << nValues_/3 << abort(FatalError);
        }
        const double tt = t;
        os_.write(reinterpret_cast<const char*>(&tt), sizeof(double));
        std::vector<double> buf(nValues_);
        forAll(v, i)
        {
            buf[3*i] = v[i].x();
            buf[3*i + 1] = v[i].y();
            buf[3*i + 2] = v[i].z();
        }
        os_.write(reinterpret_cast<const char*>(buf.data()), nValues_*sizeof(double));
        os_.flush();
    }
};

inline void writeCouplingGeometry(const fileName& history, const vectorField& x)
{
    couplingHistoryWriter w(history + ".geom", x.size());
    w.write(0, x);
}

} // End namespace fluidSolidIbInterfaces
} // End namespace Foam

#endif
