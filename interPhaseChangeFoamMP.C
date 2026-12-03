/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    interPhaseChangeFoamMP

Group
    grpMultiphaseSolvers

Description
    Solver for two incompressible, isothermal immiscible fluids with
    phase-change (e.g. cavitation).
    Uses VOF (volume of fluid) phase-fraction based interface capturing.

    The momentum and other fluid properties are of the "mixture" and a
    single momentum equation is solved.

    The set of phase-change models provided are designed to simulate cavitation
    but other mechanisms of phase-change are supported within this solver
    framework.

    Turbulence modelling is generic, i.e. laminar, RAS or LES may be selected.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "CMULES.H"
#include "subCycle.H"
#include "interfaceProperties.H"
#include "phaseChangeTwoPhaseMixture.H"
#include "turbulentTransportModel.H"
#include "pimpleControl.H"
#include "fvOptions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Solver for two incompressible, isothermal immiscible fluids with"
        " phase-change.\n"
        "Uses Multi-process cavitation model based on homogenerous mixture models."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createFields.H"
    #include "createTimeControls.H"
    #include "CourantNo.H"
    #include "setInitialDeltaT.H"

    turbulence->validate();

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"
        #include "CourantNo.H"
        #include "setDeltaT.H"

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

 


        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
                     surfaceScalarField rhoPhi
            (
                IOobject
                (
                    "rhoPhi",
                    runTime.timeName(),
                    mesh
                ),
                mesh,
                dimensionedScalar(dimMass/dimTime, Zero)
            );



            mixture->correct();

	IOdictionary MPdict
    	(
        	IOobject
        	(
            	"transportProperties",
             	U.time().constant(),
             	U.db(),
             	IOobject::MUST_READ_IF_MODIFIED,
             	IOobject::NO_WRITE
         	)
    	);	
    
	dimensionedScalar pSat_("pSat", dimPressure, MPdict);
        
	dictionary MPCoeffs_(MPdict.subDict("MultiProcessCoeffs"));


    	dimensionedScalar N0_("N0", dimless/dimLength/dimVolume, MPCoeffs_);
    	dimensionedScalar r0_("r0", dimLength, MPCoeffs_);
    	dimensionedScalar Cl_("Cl", dimless,  MPCoeffs_);
    	dimensionedScalar Cg_("Cg", dimless,  MPCoeffs_);
    	dimensionedScalar sigma_("sigma", dimPressure*dimLength,  MPCoeffs_);
    	dimensionedScalar alpha0_("alpha0", dimless, MPCoeffs_);
    	dimensionedScalar jswitch("jswitch", dimless, MPCoeffs_);
    	dimensionedScalar Gswitch("Gswitch", dimless, MPCoeffs_);
    	dimensionedScalar sCoeff("sCoeff", dimless, MPCoeffs_);

	// Regularisation of 1/sqrt(|dp|) in the bubble growth rate:
	//   sqrt(|dp|) -> |dp|/sqrt(|dp| + pEps)
	// bounds the implicit pressure coefficient by 1/sqrt(pEps)
	// (default 0.01*pSat, same idea as SchnerrSauer)
	dimensionedScalar pEps_
	(
	    "pEps",
	    dimPressure,
	    MPCoeffs_.getOrDefault<scalar>("pEps", 0.01*pSat_.value())
	);

  
	// Averaged bubble radius
	volScalarField AveR("AveR", ((N0_*r0_*r0_/3)+F1)/((N0_*r0_/3)+F0));


        // --- Solving momentum equations
            #include "MPEqn.H"



//    Info<< "\DebugInfo_1\n" << endl;
            
            interface.correct();

            #include "UEqn.H"


//    Info<< "\DebugInfo_2\n" << endl;

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
//    Info<< "\DebugInfo_3\n" << endl;
            }

            if (pimple.turbCorr())
            {
                turbulence->correct();
//    Info<< "\DebugInfo_4\n" << endl;
            }





    Info<< "M0 = "
        << M0.weightedAverage(mesh.V()).value()
        << "  Min(" << M0.name() << ") = " << min(M0).value()
        << "  Max(" << M0.name() << ") = " << max(M0).value()
        << endl;
    Info<< "M1 = "
        << M1.weightedAverage(mesh.V()).value()
        << "  Min(" << M1.name() << ") = " << min(M1).value()
        << "  Max(" << M1.name() << ") = " << max(M1).value()
        << endl;
    Info<< "M2 = "
        << M2.weightedAverage(mesh.V()).value()
        << "  Min(" << M2.name() << ") = " << min(M2).value()
        << "  Max(" << M2.name() << ") = " << max(M2).value()
        << endl;
    Info<< "M3 = "
        << M3.weightedAverage(mesh.V()).value()
        << "  Min(" << M3.name() << ") = " << min(M3).value()
        << "  Max(" << M3.name() << ") = " << max(M3).value()
        << endl;

    Info<< "Liquid phase volume fraction = "
        << alpha1.weightedAverage(mesh.V()).value()
        << "  Min(" << alpha1.name() << ") = " << min(alpha1).value()
        << "  Max(" << alpha1.name() << ") = " << max(alpha1).value()
        << endl;
 

        }

 

        runTime.write();

        runTime.printExecutionTime(Info);
//    Info<< "\DebugInfo_5\n" << endl;


    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //


