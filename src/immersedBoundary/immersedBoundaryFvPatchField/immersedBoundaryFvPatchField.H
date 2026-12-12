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

Class
    Foam::immersedBoundaryFvPatchField

Description
    Foam::immersedBoundaryFvPatchField

Author
    Hrvoje Jasak
    Modified for waveFlexIbFoam by Yuan Gao, Xuchen Liu, Jing Yuan (2026).

SourceFiles
    immersedBoundaryFvPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef immersedBoundaryFvPatchField_H
#define immersedBoundaryFvPatchField_H

#include "fvPatchField.H"
#include "immersedBoundaryFvPatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                  Class immersedBoundaryFvPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class immersedBoundaryFvPatchField
:
    public fvPatchField<Type>
{
    // Private data

        //- Local reference cast into the processor patch
        const immersedBoundaryFvPatch& ibPatch_;

        //- Local reference to fvMesh
        const fvMesh& mesh_;

        // Defining fields
        // Note: defining fields carry values on faces of the IB patch
        // represented as a triangulated surface

            //- Defining value field
            Field<Type> refValue_;

            //- Defining normal gradient field
            Field<Type> refGrad_;


        //- Does the boundary condition fix the value
        Switch fixesValue_;

        // Dead cell controls

            //- Set dead cell value
            Switch setDeadCellValue_;

            //- Dead cell value
            Type deadCellValue_;


        // Fields on the IB intersection points
        // Field size equals the number of cells intesected with the IB

            //- Time index for last update of mesh or moving boundary
            mutable label ibUpdateTimeIndex_;

            //- Patch motion counter for last IB cache update
            mutable label ibMotionIndex_;

            //- Value field
            mutable Field<Type> ibValue_;

            //- Normal gradient field
            mutable Field<Type> ibGrad_;

            //- Reconstructed fluid density at IB intersection points (for pd)
            mutable scalarField ibSurfaceDensity_;

            //- Whether ibSurfaceDensity_ matches the current IB geometry/state
            mutable bool ibSurfaceDensityValid_;


    // Private Member Functions

        //- Update IB value and gradient
        void updateIbValues() const;

        //- Impose Dirichlet BC at IB cells and return corrected cells values
        //  Calculate value and gradient on IB intersection points
        tmp<Field<Type> > imposeDirichletCondition() const;

        //- Impose Neumann BC at IB cells and return corrected cells values
        //  Calculate value and gradient on IB intersection points
        tmp<Field<Type> > imposeNeumannCondition() const;

        //- Reconstruct pressure with phase-separated donors near alpha1
        tmp<Field<Type> > imposePhaseSeparatedPressureCondition() const;

        //- Reconstruct static pressure p from phase-separated pd and rho*(g & x)
        bool reconstructHydrostaticPressureFromPd() const;

        //- Reconstruct velocity with phase-separated donors near alpha1
        tmp<Field<Type> > imposePhaseSeparatedVelocityCondition() const;

        //- Impose condition in dead cells
        void imposeDeadCondition();


        // Manipulate matrix

            //- Check and correct zero diagonal in dead cells
            void correctDiag
            (
                fvMatrix<Type>& eqn
            ) const;

            //- Impose fixed gradient condition by manipulating matrix
            //  Note: reconsider pre-factor for diffusivity
            //  HJ, 16/Apr/2012
            void correctOffDiag
            (
                fvMatrix<Type>& eqn
            ) const;


protected:

    // Protected Member Functions

        //- Does immersed boundary patch field need motion update?
        bool motionUpdateRequired() const;

        //- Execute immersed boundary patch field motion update
        virtual void motionUpdate() const;

        //- Set IB cell values
        virtual void setIbCellValues(const Field<Type>&) const;


public:

    //- Runtime type information
    TypeName(immersedBoundaryFvPatch::typeName_());


    // Static algorithm control data

        //- Number of boundary condition update iterations
        static const debug::optimisationSwitch nBcIter_;

        //- Boundary condition update tolerance
        static const debug::tolerancesSwitch bcTolerance_;

        //- Largest alpha1 admitted to the pure-air donor group (default 0.05)
        static const debug::tolerancesSwitch phaseAirAlphaMax_;

        //- Smallest alpha1 admitted to the pure-water donor group (default 0.95)
        static const debug::tolerancesSwitch phaseWaterAlphaMin_;

        //- Envelope bound factor C_b for stabilised single-phase least-squares
        static const debug::tolerancesSwitch phaseBoundFactor_;

        //- Report phase-separated donor and fallback counts
        static const debug::optimisationSwitch phaseSeparatedReport_;

        //- Relative diagonal shift applied to IB pressure matrices after
        //  cut-face coefficient removal.  This removes the null pivot of a
        //  temporarily isolated live-fluid component without changing its
        //  pressure gradient.
        static const debug::tolerancesSwitch pressureDiagRegularisation_;

        //- Relative raw-diagonal floor below which a pressure degree of
        //  freedom is pinned to its current value before the linear solve.
        static const debug::tolerancesSwitch pressurePivotFloor_;

        //- Report every pressure-matrix regularisation (invalid pivots are
        //  always reported regardless of this switch).
        static const debug::optimisationSwitch pressureMatrixReport_;


    // Constructors

        //- Construct from patch and internal field
        immersedBoundaryFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        immersedBoundaryFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given immersedBoundaryFvPatchField
        //  onto a new patch
        immersedBoundaryFvPatchField
        (
            const immersedBoundaryFvPatchField<Type>&,
            const fvPatch&,
            const DimensionedField<Type, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        immersedBoundaryFvPatchField
        (
            const immersedBoundaryFvPatchField<Type>&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchField<Type> > clone() const
        {
            return tmp<fvPatchField<Type> >
            (
                new immersedBoundaryFvPatchField<Type>(*this)
            );
        }

        //- Construct as copy setting internal field reference
        immersedBoundaryFvPatchField
        (
            const immersedBoundaryFvPatchField<Type>&,
            const DimensionedField<Type, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchField<Type> > clone
        (
            const DimensionedField<Type, volMesh>& iF
        ) const
        {
            return tmp<fvPatchField<Type> >
            (
                new immersedBoundaryFvPatchField<Type>(*this, iF)
            );
        }


    //- Destructor
    virtual ~immersedBoundaryFvPatchField()
    {}


    // Member functions

        //- Return reference to immersed boundary patch
        const immersedBoundaryFvPatch& ibPatch() const
        {
            return ibPatch_;
        }


        // Return defining fields
        // Note: defining fields carry values on faces of the IB patch
        // represented as a triangulated surface

            //- Return access to reference value
            virtual Field<Type>& refValue()
            {
                return refValue_;
            }

            //- Return reference value
            virtual const Field<Type>& refValue() const
            {
                return refValue_;
            }

            //- Return access to reference gradient
            virtual Field<Type>& refGrad()
            {
                return refGrad_;
            }

            //- Return reference gradient
            virtual const Field<Type>& refGrad() const
            {
                return refGrad_;
            }

            //- Return true if this patch field fixes a value
            virtual bool fixesValue() const
            {
                return fixesValue_;
            }

            //- Return access to fixes value switch
            Switch& fixesValue()
            {
                return fixesValue_;
            }


        //- Return fields on intersection points interacting with the IB

            //- Return IB field
            const Field<Type>& ibValue() const;

            //- Return IB surface-normal gradient
            const Field<Type>& ibGrad() const;

            //- Return IB cell field
            tmp<Field<Type> > ibCellValue() const;

            //- Return IB sample point field
            tmp<Field<Type> > ibSamplingPointValue() const;

            //- Return true if reconstructed IB surface density is current
            bool hasIbSurfaceDensity() const
            {
                return
                    !this->motionUpdateRequired()
                 && ibSurfaceDensityValid_
                 && ibSurfaceDensity_.size() == ibPatch_.ibCells().size();
            }

            //- Return reconstructed fluid density at IB intersection points
            const scalarField& ibSurfaceDensity() const
            {
                return ibSurfaceDensity_;
            }


        //- Return fields on triangular faces

            //- Return IB field
            tmp<Field<Type> > triValue() const;

            //- Return IB surface-normal gradient
            tmp<Field<Type> > triGrad() const;


        // Mapping functions

            //- Map (and resize as needed) from self given a mapping object
            virtual void autoMap
            (
                const fvPatchFieldMapper&
            )
            {}

            //- Reverse map the given fvPatchField onto this fvPatchField
            virtual void rmap
            (
                const fvPatchField<Type>&,
                const labelList&
            )
            {}


        // Evaluation functions

            //- Update the coefficients associated with the patch field
            void updateCoeffs();

            //- Initialise the evaluation of the patch field
            virtual void initEvaluate
            (
                const Pstream::commsTypes commsType = Pstream::blocking
            );

            //- Evaluate the patch field
            virtual void evaluate
            (
                const Pstream::commsTypes commsType = Pstream::blocking
            );

            //- Return the matrix diagonal coefficients corresponding to the
            //  evaluation of the value of this patchField with given weights
            virtual tmp<Field<Type> > valueInternalCoeffs
            (
                const tmp<scalarField>&
            ) const
            {
                return tmp<Field<Type> >(new Field<Type>(0));
            }

            //- Return the matrix source coefficients corresponding to the
            //  evaluation of the value of this patchField with given weights
            virtual tmp<Field<Type> > valueBoundaryCoeffs
            (
                const tmp<scalarField>&
            ) const
            {
                return tmp<Field<Type> >(new Field<Type>(0));
            }

            //- Return the matrix diagonal coefficients corresponding to the
            //  evaluation of the gradient of this patchField
            tmp<Field<Type> > gradientInternalCoeffs() const
            {
                return tmp<Field<Type> >(new Field<Type>(0));
            }

            //- Return the matrix source coefficients corresponding to the
            //  evaluation of the gradient of this patchField
            tmp<Field<Type> > gradientBoundaryCoeffs() const
            {
                return tmp<Field<Type> >(new Field<Type>(0));
            }

            //- Manipulate matrix
            virtual void manipulateMatrix(fvMatrix<Type>& matrix);


        // I-O

            //- Write
            virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#   include "immersedBoundaryFvPatchField.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
