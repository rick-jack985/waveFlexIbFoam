/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     4.0
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
License
    This file is part of waveFlexIbFoam (adapted from solids4Foam).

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

Application
    waveFlexIbFoam

Description
    Partitioned immersed-boundary fluid-structure interaction solver for free-
    surface wave interaction with flexible coastal structures on foam-extend 4.0
    and solids4Foam.

Author
    Original solids4Foam driver:
        Philip Cardiff, UCD.  All rights reserved.
        Zeljko Tukovic, FSB Zagreb.  All rights reserved.
    Modified for waveFlexIbFoam by:
        Yuan Gao, Xuchen Liu, Jing Yuan, Tsinghua University (2026).

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "physicsModel.H"

int main(int argc, char *argv[])
{
#   include "setRootCase.H"
#   include "createTime.H"

    autoPtr<physicsModel> physics = physicsModel::New(runTime);

    while (runTime.run())
    {
        physics().setDeltaT(runTime);

        runTime++;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        physics().evolve();

        physics().updateTotalFields();

        if (runTime.outputTime())
        {
            physics().writeFields(runTime);
        }

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    physics().end();

    Info<< nl << "End" << nl << endl;

    return 0;
}
