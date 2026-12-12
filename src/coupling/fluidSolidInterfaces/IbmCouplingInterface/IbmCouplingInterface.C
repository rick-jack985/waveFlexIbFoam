/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Note
    Modified for waveFlexIbFoam by Yuan Gao, Xuchen Liu, Jing Yuan (2026).

\*---------------------------------------------------------------------------*/
#include "IbmCouplingInterface.H"
#include "addToRunTimeSelectionTable.H"
#include "triSurfaceMesh.H"
#include "immersedBoundaryFvPatchFields.H"
#include "polyPatchID.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fluidSolidIbInterfaces
{

namespace
{
    bool validSolidDeformation
    (
        const fvMesh& mesh,
        const scalar minimumJacobian,
        scalar& observedMinimumJacobian,
        label& nInvalidCells
    )
    {
        observedMinimumJacobian = GREAT;
        nInvalidCells = 0;

        if (!mesh.foundObject<volTensorField>("F"))
        {
            return true;
        }

        const tensorField& deformationGradient =
            mesh.lookupObject<volTensorField>("F").internalField();

        forAll(deformationGradient, cellI)
        {
            const scalar jacobian = det(deformationGradient[cellI]);

            if (jacobian < observedMinimumJacobian)
            {
                observedMinimumJacobian = jacobian;
            }

            // Both comparisons are false for NaN; GREAT also catches Inf.
            if
            (
                !
                (
                    jacobian >= minimumJacobian
                 && jacobian < GREAT
                )
            )
            {
                ++nInvalidCells;
            }
        }

        reduce(observedMinimumJacobian, minOp<scalar>());
        reduce(nInvalidCells, sumOp<label>());

        return nInvalidCells == 0;
    }


    bool validImmersedSurfaceMotion
    (
        const triSurface& surface,
        const pointField& oldPoints,
        const pointField& newPoints,
        label& nNonFinite,
        label& nCollapsed,
        label& nFlipped
    )
    {
        nNonFinite = 0;
        nCollapsed = 0;
        nFlipped = 0;

        if
        (
            oldPoints.size() != surface.points().size()
         || newPoints.size() != surface.points().size()
        )
        {
            nCollapsed = surface.size() + 1;
            return false;
        }

        forAll(newPoints, pointI)
        {
            const scalar pointMagSqr = magSqr(newPoints[pointI]);

            // Both comparisons are false for NaN; GREAT also catches Inf.
            if (!(pointMagSqr >= 0.0 && pointMagSqr < GREAT))
            {
                ++nNonFinite;
            }
        }

        forAll(surface, faceI)
        {
            const labelledTri& tri = surface[faceI];
            const vector oldArea =
                (oldPoints[tri[1]] - oldPoints[tri[0]])
              ^ (oldPoints[tri[2]] - oldPoints[tri[0]]);
            const vector newArea =
                (newPoints[tri[1]] - newPoints[tri[0]])
              ^ (newPoints[tri[2]] - newPoints[tri[0]]);
            const scalar oldAreaSqr = magSqr(oldArea);
            const scalar newAreaSqr = magSqr(newArea);

            if
            (
                !(newAreaSqr > max(VSMALL, 1e-8*oldAreaSqr))
             || !(newAreaSqr < GREAT)
            )
            {
                ++nCollapsed;
            }
            else if ((oldArea & newArea) <= 0.0)
            {
                ++nFlipped;
            }
        }

        return !(nNonFinite || nCollapsed || nFlipped);
    }


    bool moveImmersedSurfaceWithBacktracking
    (
        immersedBoundaryPolyPatch& ibPatch,
        const pointField& referencePoints,
        const vectorField& previousDisplacement,
        const vectorField& requestedDisplacement,
        vectorField& acceptedDisplacement,
        scalar& acceptedScale,
        label& requestedNonFinite,
        label& requestedCollapsed,
        label& requestedFlipped
    )
    {
        const pointField oldPoints(ibPatch.ibMesh().points());

        if
        (
            referencePoints.size() != oldPoints.size()
         || previousDisplacement.size() != oldPoints.size()
         || requestedDisplacement.size() != oldPoints.size()
        )
        {
            requestedNonFinite = 0;
            requestedCollapsed = ibPatch.ibMesh().size() + 1;
            requestedFlipped = 0;
            acceptedScale = 0.0;
            acceptedDisplacement = previousDisplacement;
            return false;
        }

        pointField requestedPoints(referencePoints);
        requestedPoints += requestedDisplacement;

        if
        (
            validImmersedSurfaceMotion
            (
                ibPatch.ibMesh(),
                oldPoints,
                requestedPoints,
                requestedNonFinite,
                requestedCollapsed,
                requestedFlipped
            )
        )
        {
            acceptedScale = 1.0;
            acceptedDisplacement = requestedDisplacement;
            ibPatch.moveTriSurfacePoints(requestedPoints);
            return true;
        }

        const vectorField requestedIncrement
        (
            requestedDisplacement - previousDisplacement
        );

        // Preserve the previous valid state, but first try progressively
        // smaller fractions of the requested correction.  This prevents a
        // single over-aggressive Aitken update from stalling every remaining
        // outer correction at exactly the same rejected position.
        acceptedScale = 1.0;
        for (label backtrackI = 0; backtrackI < 12; ++backtrackI)
        {
            acceptedScale *= 0.5;
            vectorField trialDisplacement
            (
                previousDisplacement
              + acceptedScale*requestedIncrement
            );
            pointField trialPoints(referencePoints);
            trialPoints += trialDisplacement;

            label trialNonFinite = 0;
            label trialCollapsed = 0;
            label trialFlipped = 0;

            if
            (
                validImmersedSurfaceMotion
                (
                    ibPatch.ibMesh(),
                    oldPoints,
                    trialPoints,
                    trialNonFinite,
                    trialCollapsed,
                    trialFlipped
                )
            )
            {
                acceptedDisplacement = trialDisplacement;
                ibPatch.moveTriSurfacePoints(trialPoints);
                return true;
            }
        }

        acceptedScale = 0.0;
        acceptedDisplacement = previousDisplacement;
        return false;
    }
}

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(IbmCouplingInterface, 0);
addToRunTimeSelectionTable
(
    physicsModel, IbmCouplingInterface, fluidSolidInteraction
);
addToRunTimeSelectionTable
(
    fluidSolidIbInterface, IbmCouplingInterface, dictionary
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

IbmCouplingInterface::IbmCouplingInterface
(
    Time& runTime,
    const word& region
)
:
    fluidSolidIbInterface(typeName, runTime, region),
    relaxationFactor_
    (
        fsiProperties().lookupOrDefault<scalar>("relaxationFactor", 0.01)
    ),
    relaxationFactorMax_
    (
        fsiProperties().lookupOrDefault<scalar>
        (
            "relaxationFactorMax", relaxationFactor_
        )
    ),
    relaxationFactorMin_
    (
        fsiProperties().lookupOrDefault<scalar>
        (
            "relaxationFactorMin", min(relaxationFactor_, scalar(0.05))
        )
    ),
    predictSolid_(fsiProperties().lookupOrDefault<Switch>("predictSolid", true)),
    everystepftrcood_(fluidZonesPointsDispls()[0].size(),vector::zero),
    aitkenRelaxationFactors_(nGlobalPatches(), relaxationFactor_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// Execute partitioned Dirichlet-Neumann outer coupling for one time step:
// optional solid predictor, iterative fluid-solid fixed-point corrections,
// convergence verification, and final immersed-surface synchronization.
bool IbmCouplingInterface::evolve()
{
    // Advance every solid history level exactly once at the start of a new
    // physical time index.  In particular, do not rely on the first algebraic
    // access inside the updated-Lagrangian solver to shift D_0_0 and DD_0_0:
    // after a parallel restart that lazy path can leave the old-old fields at
    // the restart-time values.  storeOldTimes() is a no-op on later FSI outer
    // corrections at the same time index.
    solid().D().storeOldTimes();
    solid().DD().storeOldTimes();
    solid().pointD().storeOldTimes();
    solid().pointDD().storeOldTimes();
    solid().gradD().storeOldTimes();
    solid().gradDD().storeOldTimes();
    solid().sigma().storeOldTimes();

    initializeFields();
    aitkenRelaxationFactors_ = relaxationFactor_;
    everystepftrcood_=vectorField(fluidZonesPointsDispls()[0].size(),vector::zero);

    // Pre-coupling wave propagation fast path before couplingStartTime:
    // advance the fluid once per time step with the stationary immersed body.
    const scalar startCoupling =
        fsiProperties().lookupOrDefault<scalar>("couplingStartTime", 0.0);
    if (!coupled() && fluid().runTime().value() < startCoupling - SMALL)
    {
        outerCorr() = 1;
        Info<< nl << "Time = " << fluid().runTime().timeName()
            << ", pre-coupling fluid stage (couplingStartTime = "
            << startCoupling << ")" << endl;
        fluid().evolve();
        updateForce();
        solid().updateTotalFields();
        return 0;
    }

    //updateInterpolatorAndGlobalPatches();

    scalar displacementResidual = GREAT;
    scalar absoluteDisplacementResidual = GREAT;
    scalar tractionResidual = GREAT;
    bool displacementConverged = false;
    const scalar absoluteDisplacementTolerance =
        fsiProperties().lookupOrDefault<scalar>
        (
            "outerCorrAbsoluteTolerance",
            -1.0
        );
    const label minimumOuterCorrections = max
    (
        label(1),
        fsiProperties().lookupOrDefault<label>
        (
            "minimumOuterCorrections",
            2
        )
    );
    const scalar absoluteRelativeTolerance =
        fsiProperties().lookupOrDefault<scalar>
        (
            "outerCorrAbsoluteRelativeTolerance",
            0.2
        );
    const scalar absoluteReferenceDeltaT =
        fsiProperties().lookupOrDefault<scalar>
        (
            "outerCorrAbsoluteReferenceDeltaT",
            fluid().runTime().deltaT().value()
        );
    scalar effectiveAbsoluteDisplacementTolerance =
        absoluteDisplacementTolerance;

    if
    (
        absoluteDisplacementTolerance > 0.0
     && absoluteReferenceDeltaT > SMALL
    )
    {
        effectiveAbsoluteDisplacementTolerance *= min
        (
            scalar(1),
            fluid().runTime().deltaT().value()/absoluteReferenceDeltaT
        );
    }
    const scalar minimumSolidJacobian =
        fsiProperties().lookupOrDefault<scalar>
        (
            "minimumSolidJacobian",
            0.05
        );

    if (predictSolid_)
    {
        updateForce();

        if (!solid().evolve())
        {
            FatalErrorIn("IbmCouplingInterface::evolve()")
                << "Solid solver reported failure during the predictor at "
                << "time " << fluid().runTime().timeName()
                << abort(FatalError);
        }

        scalar minimumJacobian = GREAT;
        label nInvalidSolidCells = 0;
        if
        (
            !validSolidDeformation
            (
                solidMesh(),
                minimumSolidJacobian,
                minimumJacobian,
                nInvalidSolidCells
            )
        )
        {
            FatalErrorIn("IbmCouplingInterface::evolve()")
                << "Invalid solid deformation during the predictor at time "
                << fluid().runTime().timeName() << ": minimum det(F)="
                << minimumJacobian << ", invalid cells="
                << nInvalidSolidCells << ", permitted minimum="
                << minimumSolidJacobian << ". Refusing to commit this step."
                << abort(FatalError);
        }
        //solid().updateTotalFields();

        displacementResidual = updatedispls();
        absoluteDisplacementResidual = 0.0;
        forAll(residuals(), interfaceI)
        {
            absoluteDisplacementResidual = max
            (
                absoluteDisplacementResidual,
                gMax(mag(residuals()[interfaceI]))
            );
        }
        displacementConverged = false;
        //outerCorr()=0;

    }

    do
    {
        outerCorr()++;

        // Transfer the displacement from the solid to the fluid

        updateDisplacement();
	
        // Legacy solids4Foam physics models do not use a consistent bool
        // convention here: this fluid returns 0 after a successful solve,
        // whereas the active solid returns true.  Use the explicit field
        // validity guards below instead of interpreting the return value.
        fluid().evolve();

        // Complete every fixed-point correction before testing convergence.
        updateForce();
        tractionResidual = forceResidualNorm();

        if (!solid().evolve())
        {
            FatalErrorIn("IbmCouplingInterface::evolve()")
                << "Solid solver reported failure at time "
                << fluid().runTime().timeName() << ", FSI iteration "
                << outerCorr() << abort(FatalError);
        }

        scalar minimumJacobian = GREAT;
        label nInvalidSolidCells = 0;
        if
        (
            !validSolidDeformation
            (
                solidMesh(),
                minimumSolidJacobian,
                minimumJacobian,
                nInvalidSolidCells
            )
        )
        {
            FatalErrorIn("IbmCouplingInterface::evolve()")
                << "Solid-deformation guard triggered at time "
                << fluid().runTime().timeName() << ", FSI iteration "
                << outerCorr() << ": minimum det(F)=" << minimumJacobian
                << ", invalid cells=" << nInvalidSolidCells
                << ", permitted minimum=" << minimumSolidJacobian
                << ". Refusing to commit this step."
                << abort(FatalError);
        }
        displacementResidual = updatedispls();
        absoluteDisplacementResidual = 0.0;
        forAll(residuals(), interfaceI)
        {
            absoluteDisplacementResidual = max
            (
                absoluteDisplacementResidual,
                gMax(mag(residuals()[interfaceI]))
            );
        }
        const label requiredOuterCorrections =
            coupled() ? minimumOuterCorrections : 1;
        const bool relativeDisplacementConverged =
            displacementResidual <= outerCorrTolerance();
        const bool absoluteDisplacementConverged =
            effectiveAbsoluteDisplacementTolerance > 0.0
         && absoluteDisplacementResidual
            <= effectiveAbsoluteDisplacementTolerance
         && displacementResidual <= absoluteRelativeTolerance;

        displacementConverged =
            outerCorr() >= requiredOuterCorrections
         &&
            (
                relativeDisplacementConverged
             || absoluteDisplacementConverged
            );

        Info<< "FSI convergence: displacement=" << displacementResidual
            << " (relative limit " << outerCorrTolerance()
            << "), absolute displacement="
            << absoluteDisplacementResidual << " (effective absolute limit "
            << effectiveAbsoluteDisplacementTolerance
            << ", configured " << absoluteDisplacementTolerance
            << ", absolute-relative limit " << absoluteRelativeTolerance
            << "), corrections=" << outerCorr() << "/"
            << requiredOuterCorrections << ", traction="
            << tractionResidual << " (limit " << forceCorrTolerance()
            << ")" << endl;
        
    }
    while
    (
        (
            !displacementConverged
         || (forceCorrTolerance() > 0.0 && tractionResidual > forceCorrTolerance())
        )
     && outerCorr() < nOuterCorr()
    );

    if
    (
        !displacementConverged
     || (forceCorrTolerance() > 0.0 && tractionResidual > forceCorrTolerance())
    )
    {
        FatalErrorIn("IbmCouplingInterface::evolve()")
            << "FSI coupling did not converge at time "
            << fluid().runTime().timeName() << " after " << outerCorr()
            << " corrections: displacement residual="
            << displacementResidual << " (limit "
            << outerCorrTolerance() << "), absolute displacement residual="
            << absoluteDisplacementResidual << " (limit "
            << effectiveAbsoluteDisplacementTolerance << ", configured "
            << absoluteDisplacementTolerance << "), traction residual="
            << tractionResidual << " (limit " << forceCorrTolerance()
            << "). Refusing to synchronize or commit a non-converged step; "
            << "restart from the latest written time with a smaller time-step."
            << abort(FatalError);
    }

    if (!synchronizeImmersedSurfaceToSolid())
    {
        FatalErrorIn("IbmCouplingInterface::evolve()")
            << "The final immersed-surface target is invalid at time "
            << fluid().runTime().timeName() << ". Refusing to commit a solid "
            << "state that is not represented by the FTR geometry."
            << abort(FatalError);
    }

    solid().updateTotalFields();

    if (fsiProperties().found("couplingHistory"))
    {
        const dictionary& ch = fsiProperties().subDict("couplingHistory");
        const label interfaceI = 0;
        const scalar t = fluid().runTime().value();
        const vectorField& tr = solidZoneTractions()[interfaceI];
        const vectorField& d = fluidZonesPointsDispls()[interfaceI];
        if (Pstream::master())
        {
            if (tractionHistoryWriter_.empty())
            {
                const scalar restartStartTime =
                    fluid().runTime().startTime().value();
                const fileName tn = fileName(ch.lookup("traction")).expand();
                const fileName dn = fileName(ch.lookup("displacement")).expand();
                tractionHistoryWriter_.reset
                (
                    new couplingHistoryWriter(tn, tr.size(), restartStartTime)
                );
                writeCouplingGeometry(tn, solidReferenceFaceCentres(interfaceI));
                displacementHistoryWriter_.reset
                (
                    new couplingHistoryWriter(dn, d.size(), restartStartTime)
                );
                writeCouplingGeometry(dn, referenceIbPoints()[interfaceI]);
            }
            tractionHistoryWriter_().write(t, tr);
            displacementHistoryWriter_().write(t, d);
        }
    }

    // Optional: correct fluid mesh to avoid build-up of interface position
    // errors
    /*if (additionalMeshCorrection())
    {
        // Transfer the displacement from the solid to the fluid, where we will
        // use no relaxation; in that way, we can force the solid and fluid
        // interfaces to stay aligned
        forAll(fluid().globalPatches(), interfaceI)
        {
            fluidZonesPointsDisplsPrev()[interfaceI] =
                fluidZonesPointsDispls()[interfaceI];

            fluidZonesPointsDispls()[interfaceI] += residuals()[interfaceI];
        }

        // Move the fluid mesh
        moveFluidMesh();
    }*/

    return 0;
}


// Apply relaxed interface displacement corrections (fixed initial relaxation
// followed by Aitken dynamic under-relaxation) and update the moving immersed-
// surface geometry and wall velocity.
void IbmCouplingInterface::updateDisplacement()
{ 
    Info<< nl << "Time = " << fluid().runTime().timeName()
        << ", iteration: " << outerCorr() << endl;

    if (outerCorr() < 3)
    {
        Info<< "Current fsi under-relaxation factor (fixed): "
            << relaxationFactor_ << endl;
        

        forAll(fluid().globalPatches(), interfaceI)
        {
            polyPatchID patchID
	    (
		fluidPatchNames()[interfaceI],
		fluidMesh().boundaryMesh()
	    );
           /* triSurfaceMesh ftrIbSurface_
	    (
		IOobject
		(
		    fluidPatchNames()[interfaceI]  + ".ftr",
		    fluidMesh().time().constant(),//fluid().mesh().time().constant(),      // instance
		    "triSurface",                // local
		    fluidMesh(),//mesh,                        // registry
		    IOobject::MUST_READ,
		    IOobject::AUTO_WRITE
		)
	    );*/
            fluidZonesPointsDisplsPrev()[interfaceI] =
                fluidZonesPointsDispls()[interfaceI];

            fluidZonesPointsDispls()[interfaceI] +=
                relaxationFactor_*residuals()[interfaceI];
            
    
    immersedBoundaryFvPatchVectorField& ibpatchField =
        refCast<immersedBoundaryFvPatchVectorField>
        (
            fluid().U().boundaryField()[patchID.index()]
        );
        const immersedBoundaryPolyPatch& cibpatch =
        refCast<const immersedBoundaryPolyPatch>
        (
            fluidMesh().boundaryMesh()[patchID.index()]
        );

    
    immersedBoundaryPolyPatch& ibpatch =
        const_cast<immersedBoundaryPolyPatch&>(cibpatch);
        if(outerCorr() == 1)
        {
        	everystepftrcood_ = ibpatch.ibMesh().coordinates();
        }
	        vectorField acceptedDisplacement;
	        scalar acceptedScale = 0.0;
	        label nNonFinite = 0;
	        label nCollapsed = 0;
	        label nFlipped = 0;

	        const bool motionAccepted =
	            moveImmersedSurfaceWithBacktracking
	            (
	                ibpatch,
	                referenceIbPoints()[interfaceI],
	                fluidZonesPointsDisplsPrev()[interfaceI],
	                fluidZonesPointsDispls()[interfaceI],
	                acceptedDisplacement,
	                acceptedScale,
	                nNonFinite,
	                nCollapsed,
	                nFlipped
	            );

	        fluidZonesPointsDispls()[interfaceI] = acceptedDisplacement;

	        if (Pstream::master() && acceptedScale < 1.0)
	        {
	            if (motionAccepted)
	            {
	                WarningIn("IbmCouplingInterface::updateDisplacement()")
	                    << "Backtracked immersed-surface correction on interface "
	                    << interfaceI << " at time "
	                    << fluid().runTime().timeName() << ", iteration "
	                    << outerCorr() << " to scale " << acceptedScale
	                    << " after the full correction produced: non-finite "
	                    << "points=" << nNonFinite << ", collapsed triangles="
	                    << nCollapsed << ", flipped triangles=" << nFlipped
	                    << endl;
	            }
	            else
	            {
	                WarningIn("IbmCouplingInterface::updateDisplacement()")
	                    << "Rejected invalid immersed-surface motion on interface "
	                    << interfaceI << " at time "
	                    << fluid().runTime().timeName() << ", iteration "
	                    << outerCorr() << ": non-finite points=" << nNonFinite
	                    << ", collapsed triangles=" << nCollapsed
	                    << ", flipped triangles=" << nFlipped
	                    << ". Retained the previous absolute displacement."
	                    << endl;
	            }
	        }
	        // Enforce no slip on the moving immersed surface.  refValue is
	        // stored on tri faces, so use the motion of the face centres.
	        ibpatchField.refValue() =
	        (
	            ibpatch.ibMesh().coordinates() - everystepftrcood_
	        )/fluidMesh().time().deltaT().value();
   
        }
        
    }
    
    else
    {
        forAll(fluid().globalPatches(), interfaceI)
        {
            polyPatchID patchID
	    (
		fluidPatchNames()[interfaceI],
		fluidMesh().boundaryMesh()
	    );
            /*triSurfaceMesh ftrIbSurface_
	    (
		IOobject
		(
		    fluidPatchNames()[interfaceI]  + ".ftr",
		    fluidMesh().time().constant(),//fluid().mesh().time().constant(),      // instance
		    "triSurface",                // local
		    fluidMesh(),//mesh,                        // registry
		    IOobject::MUST_READ,
		    IOobject::AUTO_WRITE
		)
	    );*/
            // Update Aitken dynamic under-relaxation factor.
            const vectorField residualCorrection
            (
                residuals()[interfaceI] - residualsPrev()[interfaceI]
            );
            const scalar residualCorrectionNormSqr = sum
            (
                residualCorrection & residualCorrection
            );

	    if (residualCorrectionNormSqr > SMALL)
	    {
            aitkenRelaxationFactors_[interfaceI] =
                -aitkenRelaxationFactors_[interfaceI]
               *(
                    sum(residualsPrev()[interfaceI] & residualCorrection)
                   /residualCorrectionNormSqr
                );
            }
            if (Pstream::parRun())
            {
                if (!Pstream::master())
                {
                    aitkenRelaxationFactors_[interfaceI] = 0.0;
                }

                // Pass to all procs
                reduce(aitkenRelaxationFactors_[interfaceI], sumOp<scalar>());
            }

            aitkenRelaxationFactors_[interfaceI] =
                mag(aitkenRelaxationFactors_[interfaceI]);

            aitkenRelaxationFactors_[interfaceI] = min
            (
                max
                (
                    aitkenRelaxationFactors_[interfaceI],
                    relaxationFactorMin_
                ),
                relaxationFactorMax_
            );

            Info<< "Current fsi under-relaxation factor (aitken) of "
                << fluidMesh().boundary()
                   [
                       fluid().globalPatches()[interfaceI].patch().index()
                   ].name()
                << ": " << aitkenRelaxationFactors_[interfaceI] << endl;

            fluidZonesPointsDisplsPrev()[interfaceI] =
                fluidZonesPointsDispls()[interfaceI];
                
           //vectorField fluidzonepointsdisplbd(fluidZonesPointsDisplsPrev()[interfaceI].size(),vector::zero);

            fluidZonesPointsDispls()[interfaceI] +=
                aitkenRelaxationFactors_[interfaceI]*residuals()[interfaceI];


    immersedBoundaryFvPatchVectorField& ibpatchField =
        refCast<immersedBoundaryFvPatchVectorField>
        (
            fluid().U().boundaryField()[patchID.index()]
        );

        const immersedBoundaryPolyPatch& cibpatch =
        refCast<const immersedBoundaryPolyPatch>
        (
            fluidMesh().boundaryMesh()[patchID.index()]
        );

    
    immersedBoundaryPolyPatch& ibpatch =
        const_cast<immersedBoundaryPolyPatch&>(cibpatch);
	        vectorField acceptedDisplacement;
	        scalar acceptedScale = 0.0;
	        label nNonFinite = 0;
	        label nCollapsed = 0;
	        label nFlipped = 0;

	        const bool motionAccepted =
	            moveImmersedSurfaceWithBacktracking
	            (
	                ibpatch,
	                referenceIbPoints()[interfaceI],
	                fluidZonesPointsDisplsPrev()[interfaceI],
	                fluidZonesPointsDispls()[interfaceI],
	                acceptedDisplacement,
	                acceptedScale,
	                nNonFinite,
	                nCollapsed,
	                nFlipped
	            );

	        fluidZonesPointsDispls()[interfaceI] = acceptedDisplacement;

	        if (Pstream::master() && acceptedScale < 1.0)
	        {
	            if (motionAccepted)
	            {
	                WarningIn("IbmCouplingInterface::updateDisplacement()")
	                    << "Backtracked immersed-surface correction on interface "
	                    << interfaceI << " at time "
	                    << fluid().runTime().timeName() << ", iteration "
	                    << outerCorr() << " to scale " << acceptedScale
	                    << " after the full correction produced: non-finite "
	                    << "points=" << nNonFinite << ", collapsed triangles="
	                    << nCollapsed << ", flipped triangles=" << nFlipped
	                    << endl;
	            }
	            else
	            {
	                WarningIn("IbmCouplingInterface::updateDisplacement()")
	                    << "Rejected invalid immersed-surface motion on interface "
	                    << interfaceI << " at time "
	                    << fluid().runTime().timeName() << ", iteration "
	                    << outerCorr() << ": non-finite points=" << nNonFinite
	                    << ", collapsed triangles=" << nCollapsed
	                    << ", flipped triangles=" << nFlipped
	                    << ". Retained the previous absolute displacement."
	                    << endl;
	            }
	        }

            ibpatchField.refValue() =
                (ibpatch.ibMesh().coordinates() - everystepftrcood_)
               /fluidMesh().time().deltaT().value();
        }
    }
    
    

    // Update movingWallPressure boundary conditions, if found
    fluidSolidIbInterface::updateMovingWallPressureAcceleration();

    // Update elasticWallPressure boundary conditions, if found
    fluidSolidIbInterface::updateElasticWallPressureAcceleration();

    // Make sure that displacement on all processors is equal to one
    // calculated on master processor
    //fluidSolidIbInterface::syncFluidZonePointsDispl(fluidZonesPointsDispls());
}



vectorField IbmCouplingInterface::solidReferenceFaceCentres
(
    const label interfaceI
)
{
    // Same patch as updateForce(): global solid faces on reference points.
    standAlonePatch solidZone =
        solid().globalPatches()[interfaceI].globalPatch();
    pointField& zonePoints = const_cast<pointField&>(solidZone.points());
    forAll(solidPoints()[interfaceI], pointI)
    {
        zonePoints[pointI] = solidPoints()[interfaceI][pointI];
    }
    vectorField centres(solidZone.size());
    forAll(solidZone, faceI)
    {
        centres[faceI] = solidZone[faceI].centre(zonePoints);
    }
    return centres;
}


bool IbmCouplingInterface::synchronizeImmersedSurfaceToSolid()
{
    List<pointField> targetPoints(nGlobalPatches());
    bool allTargetsValid = true;

    scalar fluidMinX = GREAT;
    scalar fluidMinY = GREAT;
    scalar fluidMinZ = GREAT;
    scalar fluidMaxX = -GREAT;
    scalar fluidMaxY = -GREAT;
    scalar fluidMaxZ = -GREAT;
    const pointField& localFluidPoints = fluidMesh().points();

    forAll(localFluidPoints, pointI)
    {
        fluidMinX = min(fluidMinX, localFluidPoints[pointI].x());
        fluidMinY = min(fluidMinY, localFluidPoints[pointI].y());
        fluidMinZ = min(fluidMinZ, localFluidPoints[pointI].z());
        fluidMaxX = max(fluidMaxX, localFluidPoints[pointI].x());
        fluidMaxY = max(fluidMaxY, localFluidPoints[pointI].y());
        fluidMaxZ = max(fluidMaxZ, localFluidPoints[pointI].z());
    }

    reduce(fluidMinX, minOp<scalar>());
    reduce(fluidMinY, minOp<scalar>());
    reduce(fluidMinZ, minOp<scalar>());
    reduce(fluidMaxX, maxOp<scalar>());
    reduce(fluidMaxY, maxOp<scalar>());
    reduce(fluidMaxZ, maxOp<scalar>());

    const scalar surfaceBoundsTolerance =
        fsiProperties().lookupOrDefault<scalar>
        (
            "immersedSurfaceBoundsTolerance",
            1e-8
        );

    // Validate every interface before moving any of them.  This makes the
    // final solid/FTR commit transactional for multi-interface cases.
    forAll(fluid().globalPatches(), interfaceI)
    {
        polyPatchID patchID
        (
            fluidPatchNames()[interfaceI],
            fluidMesh().boundaryMesh()
        );
        const immersedBoundaryPolyPatch& ibPatch =
            refCast<const immersedBoundaryPolyPatch>
            (
                fluidMesh().boundaryMesh()[patchID.index()]
            );

        const pointField& oldPoints = ibPatch.ibMesh().points();
        const pointField& referencePoints =
            referenceIbPoints()[interfaceI];

        if
        (
            referencePoints.size() != oldPoints.size()
         || ftrpointsdispls()[interfaceI].size() != oldPoints.size()
        )
        {
            if (Pstream::master())
            {
                WarningIn
                (
                    "IbmCouplingInterface::"
                    "synchronizeImmersedSurfaceToSolid()"
                )
                    << "Point count mismatch on interface " << interfaceI
                    << ": current=" << oldPoints.size() << ", reference="
                    << referencePoints.size() << ", solid target="
                    << ftrpointsdispls()[interfaceI].size() << endl;
            }

            allTargetsValid = false;
            continue;
        }

        targetPoints[interfaceI] = referencePoints;
        targetPoints[interfaceI] += ftrpointsdispls()[interfaceI];

        label nOutsideFluidBounds = 0;
        forAll(targetPoints[interfaceI], pointI)
        {
            const point& p = targetPoints[interfaceI][pointI];
            if
            (
                p.x() < fluidMinX - surfaceBoundsTolerance
             || p.x() > fluidMaxX + surfaceBoundsTolerance
             || p.y() < fluidMinY - surfaceBoundsTolerance
             || p.y() > fluidMaxY + surfaceBoundsTolerance
             || p.z() < fluidMinZ - surfaceBoundsTolerance
             || p.z() > fluidMaxZ + surfaceBoundsTolerance
            )
            {
                ++nOutsideFluidBounds;
            }
        }

        if (nOutsideFluidBounds)
        {
            if (Pstream::master())
            {
                WarningIn
                (
                    "IbmCouplingInterface::"
                    "synchronizeImmersedSurfaceToSolid()"
                )
                    << "Invalid exact solid/FTR target on interface "
                    << interfaceI << " at time "
                    << fluid().runTime().timeName() << ": "
                    << nOutsideFluidBounds << " points lie outside global "
                    << "fluid bounds [(" << fluidMinX << ' ' << fluidMinY
                    << ' ' << fluidMinZ << "), (" << fluidMaxX << ' '
                    << fluidMaxY << ' ' << fluidMaxZ << ")] with tolerance "
                    << surfaceBoundsTolerance << endl;
            }

            allTargetsValid = false;
        }

        label nNonFinite = 0;
        label nCollapsed = 0;
        label nFlipped = 0;

        if
        (
            !validImmersedSurfaceMotion
            (
                ibPatch.ibMesh(),
                oldPoints,
                targetPoints[interfaceI],
                nNonFinite,
                nCollapsed,
                nFlipped
            )
        )
        {
            if (Pstream::master())
            {
                WarningIn
                (
                    "IbmCouplingInterface::"
                    "synchronizeImmersedSurfaceToSolid()"
                )
                    << "Invalid exact solid/FTR target on interface "
                    << interfaceI << " at time "
                    << fluid().runTime().timeName() << ": non-finite points="
                    << nNonFinite << ", collapsed triangles=" << nCollapsed
                    << ", flipped triangles=" << nFlipped << endl;
            }

            allTargetsValid = false;
        }
    }

    if (!allTargetsValid)
    {
        return false;
    }

    forAll(fluid().globalPatches(), interfaceI)
    {
        polyPatchID patchID
        (
            fluidPatchNames()[interfaceI],
            fluidMesh().boundaryMesh()
        );
        immersedBoundaryFvPatchVectorField& ibPatchField =
            refCast<immersedBoundaryFvPatchVectorField>
            (
                fluid().U().boundaryField()[patchID.index()]
            );
        const immersedBoundaryPolyPatch& constIbPatch =
            refCast<const immersedBoundaryPolyPatch>
            (
                fluidMesh().boundaryMesh()[patchID.index()]
            );
        immersedBoundaryPolyPatch& ibPatch =
            const_cast<immersedBoundaryPolyPatch&>(constIbPatch);

        const scalar maxCorrection = gMax
        (
            mag(targetPoints[interfaceI] - ibPatch.ibMesh().points())
        );

        ibPatch.moveTriSurfacePoints(targetPoints[interfaceI]);
        fluidZonesPointsDisplsPrev()[interfaceI] =
            fluidZonesPointsDispls()[interfaceI];
        fluidZonesPointsDispls()[interfaceI] =
            ftrpointsdispls()[interfaceI];

        ibPatchField.refValue() =
            (ibPatch.ibMesh().coordinates() - everystepftrcood_)
           /fluidMesh().time().deltaT().value();

        Info<< "Exact solid/FTR synchronization for interface " << interfaceI
            << ": max correction=" << maxCorrection << endl;
    }

    return true;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluidSolidIbInterface

} // End namespace Foam

// ************************************************************************* //
