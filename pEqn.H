{
    volScalarField rAU("rAU", 1.0/UEqn.A());
    surfaceScalarField rAUf("rAUf", fvc::interpolate(rAU));
    volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U, p_rgh));

// Info<< "\DebugInfo_PEqn_1\n" << endl;


    surfaceScalarField phiHbyA
    (
        "phiHbyA",
        fvc::flux(HbyA)
      + fvc::interpolate(rho*rAU)*fvc::ddtCorr(U, phi)
    );

 //Info<< "\DebugInfo_PEqn_2\n" << endl;
    adjustPhi(phiHbyA, U, p_rgh);

    surfaceScalarField phig
    (
        (
            interface.surfaceTensionForce()
          - ghf*fvc::snGrad(rho)
        )*rAUf*mesh.magSf()
    );

 //Info<< "\DebugInfo_PEqn_3\n" << endl;
    phiHbyA += phig;


 //Info<< "\DebugInfo_PEqn_4\n" << endl;


    // Update the pressure BCs to ensure flux consistency
    constrainPressure(p_rgh, U, phiHbyA, rAUf);

 //Info<< "\DebugInfo_PEqn_5\n" << endl;

    // mixture->vDotP() removed: its result was unused and it contains an
    // unregularised 1/sqrt(|p0 - p - 2 sigma/R|) (p0 = 0) that can trip SIGFPE




    volScalarField phiHbyA_("phiHbyA",  fvc::div(phiHbyA));

//    Info<< "phiHbyA_ = "
//       << phiHbyA_.weightedAverage(mesh.V()).value()
//        << "  Min(" << phiHbyA_.name() << ") = " << min(phiHbyA_).value()
//        << "  Max(" << phiHbyA_.name() << ") = " << max(phiHbyA_).value()
//        << endl;

    volScalarField lapP_("lapP_",  fvc::laplacian(rAUf, p_rgh));

//    Info<< "lapP_ = "
//       << lapP_.weightedAverage(mesh.V()).value()
//        << "  Min(" << lapP_.name() << ") = " << min(lapP_).value()
//        << "  Max(" << lapP_.name() << ") = " << max(lapP_).value()
//        << endl;


    volScalarField LHS("LHS",  phiHbyA_ - lapP_);

//    Info<< "LHS = "
//       << LHS.weightedAverage(mesh.V()).value()
//        << "  Min(" << LHS.name() << ") = " << min(LHS).value()
//        << "  Max(" << LHS.name() << ") = " << max(LHS).value()
//        << endl;


//    Info<< "alpha1 = "
//       << alpha1.weightedAverage(mesh.V()).value()
//        << "  Min(" << alpha1.name() << ") = " << min(alpha1).value()
//        << "  Max(" << alpha1.name() << ") = " << max(alpha1).value()
//        << endl;

    // driving pressure difference from the previous iterate,
    // dp = pSat - p - 2*sigma/R  with  p = p_rgh + rho*gh
    // (same definition as the implicit term below)
    volScalarField dpR("dpR", pSat_ - (p_rgh + rho*gh) - 2.0*sigma_/AveR);

    // Linearised coefficient: source = gR/rho2*(p - pSat + 2 sigma/R)
    // with gR ~ 1/sqrt(|dp|).  Unregularised, gR -> infinity as dp -> 0,
    // so a tiny |dp| from the previous iterate gives a huge coefficient and
    // an overshooting source when p moves.  sqrt(|dp| + pEps) bounds it.
    volScalarField gR(
	"gR",
	-4.0/3.0*constant::mathematical::pi*(rho1-rho2)*3.0*F2*alpha1
//	 /(alpha0_+alpha1*(1.0-alpha1))
	*sCoeff*(Cg_*pos(dpR) + Cl_*neg(dpR))
	*0.8164965*sqrt(1.0/rho1)/sqrt(mag(dpR) + pEps_)
	);


//    Info<< "gR = "
//       << gR.weightedAverage(mesh.V()).value()
//        << "  Min(" << gR.name() << ") = " << min(gR).value()
//        << "  Max(" << gR.name() << ") = " << max(gR).value()
//        << endl;

//    volScalarField js(
//	"js", 
//	N0_*(alpha1*Cg_*pos(pSat_-p_rgh-2.0*sigma_/r0_)-(1.0-alpha1)*Cl_*neg(pSat_-p_rgh-2.0*sigma_/r0_))
//	*0.8164965*sqrt(1.0/rho1*mag(pSat_+rho*gh-p_rgh-2.0*sigma_/r0_)*jswitch)
//	-4.0/3.0*constant::mathematical::pi*(rho1-rho2)*alpha1*alpha1*r0_*r0_*r0_
 //               *N0_*(Cg_*pos(pSat_-p_rgh-2.0*sigma_/r0_)+Cl_*neg(pSat_-p_rgh-2.0*sigma_/r0_))
//	*0.8164965*sqrt(1.0/rho1/mag(pSat_+rho*gh-p_rgh-2.0*sigma_/r0_))
//
//	);



    dimensionedScalar dimCoeff("dimCoeff", dimMass/dimVolume, 1);


 //Info<< "\DebugInfo_PEqn_6\n" << endl;

    while (pimple.correctNonOrthogonal())
    {
        fvScalarMatrix p_rghEqn
        (
            fvc::div(phiHbyA) - fvm::laplacian(rAUf, p_rgh)
	==
                         -gR/rho2*(pSat_- rho*gh - 2.0*sigma_/AveR)
     	    +  fvm::Sp(gR/rho2, p_rgh)
	
	
          );

 //Info<< "\DebugInfo_PEqn_7\n" << endl;

       p_rghEqn.setReference(pRefCell, pRefValue);

        p_rghEqn.solve(mesh.solver(p_rgh.select(pimple.finalInnerIter())));

//    Info<< "p_rgh = "
//       << p_rgh.weightedAverage(mesh.V()).value()
//        << "  Min(" << p_rgh.name() << ") = " << min(p_rgh).value()
//        << "  Max(" << p_rgh.name() << ") = " << max(p_rgh).value()
//        << endl;



 //Info<< "\DebugInfo_PEqn_8\n" << endl;

        if (pimple.finalNonOrthogonalIter())
        {
            phi = phiHbyA + p_rghEqn.flux();

            U = HbyA + rAU*fvc::reconstruct((phig + p_rghEqn.flux())/rAUf);
            U.correctBoundaryConditions();
            fvOptions.correct(U);
        }
    }

    p == p_rgh + rho*gh;

    if (p_rgh.needReference())
    {
        p += dimensionedScalar
        (
            "p",
            p.dimensions(),
            pRefValue - getRefCellValue(p, pRefCell)
        );
        p_rgh = p - rho*gh;
    }

    volScalarField pRef("pRef", p_rgh - mixture->pSat());


//    Info<< "pRef = "
//       << pRef.weightedAverage(mesh.V()).value()
//        << "  Min(" << pRef.name() << ") = " << min(pRef).value()
//        << "  Max(" << pRef.name() << ") = " << max(pRef).value()
//        << endl;

}
