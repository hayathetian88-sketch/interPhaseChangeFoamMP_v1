{	


	F0 = M0*alpha1;
	F1 = M1*alpha1;
	F2 = M2*alpha1;
	F3 = M3*alpha1;



    volScalarField divU
    (
        mesh.moving()
      ? fvc::div(phi + mesh.phi())
      : fvc::div(phi)
    );



//    Info<< "AveR = "
//        << AveR.weightedAverage(mesh.V()).value()
//        << "  Min(" << AveR.name() << ") = " << min(AveR).value()
//        << "  Max(" << AveR.name() << ") = " << max(AveR).value()
//        << endl;



// expansion/shrinkage speed of bubble
    // driving pressure difference  dp = pSat - p - 2*sigma/R,  p = p_rgh + rho*gh
    volScalarField dpR("dpR", pSat_ - (p_rgh + rho*gh) - 2.0*sigma_/AveR);

    volScalarField gR(
	"gR",
	((1.0-alpha1)*Cg_*pos(dpR)-alpha1*Cl_*neg(dpR))
                /(alpha0_+alpha1*(1.0-alpha1))
	// regularised sqrt(|dp|), consistent with the implicit form in pEqn.H
	*0.8164965*sqrt(1.0/rho1)*mag(dpR)/sqrt(mag(dpR) + pEps_)
//	(Cg_*pos(pSat_-p_rgh-2.0*sigma_/AveR)-Cl_*neg(pSat_-p_rgh-2.0*sigma_/AveR))
//	*0.8164965*sqrt(1.0/rho1*mag(pSat_+rho*gh-p_rgh-2.0*sigma_/AveR))
	);


//    Info<< "G(R) = "
//       << gR.weightedAverage(mesh.V()).value()
//        << "  Min(" << gR.name() << ") = " << min(gR).value()
//        << "  Max(" << gR.name() << ") = " << max(gR).value()
//        << endl;



// inception speed of bubble
    volScalarField js(
	"js", 
//	N0_*(alpha1*Cg_*pos(pSat_-p_rgh-2.0*sigma_/r0_)-(1.0-alpha1)*Cl_*neg(pSat_-p_rgh-2.0*sigma_/r0_))
//	*0.8164965*sqrt(1.0/rho1*mag(pSat_+rho*gh-p_rgh-2.0*sigma_/r0_)*jswitch)
	N0_*(Cg_*pos(pSat_-p_rgh-2.0*sigma_/r0_)-Cl_*neg(pSat_-p_rgh-2.0*sigma_/r0_))
	*0.8164965*sqrt(1.0/rho1*mag(pSat_+rho*gh-p_rgh-2.0*sigma_/r0_))
	);

//    Info<< "Js = "
//       << js.weightedAverage(mesh.V()).value()
//        << "  Min(" << js.name() << ") = " << min(js).value()
//        << "  Max(" << js.name() << ") = " << max(js).value()
//        << endl;



    dimensionedScalar dimCorr("dimCorr", dimArea/dimMass/dimVelocity, 1);

    dimensionedScalar zero_F0("zero_F0", dimless/dimVolume, 0);
    dimensionedScalar zero_F1("zero_F1", dimLength/dimVolume, 0);
    dimensionedScalar zero_F2("zero_F2", dimArea/dimVolume, 0);
    dimensionedScalar zero_F3("zero_F3", dimVolume/dimVolume, 0);


//    volScalarField fx0("fx0", alpha1*js);
//    volScalarField fx3("fx3", Gswitch*alpha1*r0_*r0_*r0_*js+3.0*gR*F2);

    volScalarField fx0("fx0", alpha1*js);
    volScalarField fx3("fx3", jswitch*Gswitch*alpha1*r0_*r0_*r0_*js+3.0*gR*F2);



        fvScalarMatrix F0Eqn
        (
           fv::EulerDdtScheme<scalar>(mesh).fvmDdt(F0)
          + fv::gaussConvectionScheme<scalar>
            (
                mesh,
                phi,
                upwind<scalar>(mesh, phi)
            ).fvmDiv(phi, F0)
          - fvm::Sp(divU, F0)
         ==
            fx0 - fvm::Sp(4.0/3.0*constant::mathematical::pi*fx3,F0)
        );

      F0Eqn.solve();

	F0  =   max(F0, zero_F0);

   	 volScalarField fx1("fx1", jswitch*Gswitch*alpha1*r0_*js+gR*F0);


        fvScalarMatrix F1Eqn
        (
           fv::EulerDdtScheme<scalar>(mesh).fvmDdt(F1)
          + fv::gaussConvectionScheme<scalar>
            (
                mesh,
                phi,
                upwind<scalar>(mesh, phi)
            ).fvmDiv(phi, F1)
          - fvm::Sp(divU, F1)
         ==
            fx1- fvm::Sp(4.0/3.0*constant::mathematical::pi*fx3,F1)
        );

        F1Eqn.solve();

	F1  =   max(F1, zero_F1);

	forAll(F1, cellI)
	{
	if (F0[cellI] == 0)
	F1[cellI]=0;
	}
 

    volScalarField fx2("fx2", jswitch*Gswitch*alpha1*r0_*r0_*js+2.0*gR*F1);

        fvScalarMatrix F2Eqn
        (
           fv::EulerDdtScheme<scalar>(mesh).fvmDdt(F2)
          + fv::gaussConvectionScheme<scalar>
            (
                mesh,
                phi,
                upwind<scalar>(mesh, phi)
            ).fvmDiv(phi, F2)
          - fvm::Sp(divU, F2)
         ==
            fx2- fvm::Sp(4.0/3.0*constant::mathematical::pi*fx3,F2)

        );

        F2Eqn.solve();

	F2  =   max(F2, zero_F2);

	forAll(F2, cellI)
	{
	if (F1[cellI] == 0)
	F2[cellI]=0;
	}

 
	fx3 = (jswitch*Gswitch*alpha1*r0_*r0_*r0_*js+3.0*gR*F2) * alpha1;

// fvScalarMatrix F3Eqn
//        (
//            fv::EulerDdtScheme<scalar>(mesh).fvmDdt(F3)
//          + fv::gaussConvectionScheme<scalar>
//            (
//                mesh,
//                phi,
//                upwind<scalar>(mesh, phi)
//            ).fvmDiv(phi, F3)
//          - fvm::Sp(divU, F3)
//         ==
//            alpha1*alpha1*r0_*r0_*r0_*js
//            +alpha1*3.0*gR*F2
//        );

        fvScalarMatrix F3Eqn
        (
           fv::EulerDdtScheme<scalar>(mesh).fvmDdt(F3)
          + fv::gaussConvectionScheme<scalar>
            (
                mesh,
                phi,
                upwind<scalar>(mesh, phi)
            ).fvmDiv(phi, F3)
          - fvm::Sp(divU, F3)
         ==
           fx3
        );

        F3Eqn.solve();



//volScalarField FX0
//(
//    "FX0",
//    alpha1*js
//);




//volScalarField FX1
//(
//    "FX1",
//    alpha1*r0_*js+gR*F0
//);



//volScalarField FX2
//(
//    "FX2",
//    alpha1*r0_*r0_*js+2*gR*F1
//);



//volScalarField FX3
//(
//    "FX3",
//    alpha1*r0_*r0_*r0_*js+3*gR*F2
//);



//volScalarField FVX
//(
//    "FVX",
//    4*constant::mathematical::pi/3*FX3
//);




//	FX3 = FX3*alpha1;
//	FX2 = FX2-F2*FVX;
//	FX2 = FX2*alpha1;
//    Info<< "FX2 = "
//       << FX2.weightedAverage(mesh.V()).value()
//        << "  Min(" << FX2.name() << ") = " << min(FX2).value()
//        << "  Max(" << FX2.name() << ") = " << max(FX2).value()
//        << endl;

//	FX1 = FX1-F1*FVX;
//	FX1 = FX1*alpha1;
//    Info<< "FX1 = "
//        << FX1.weightedAverage(mesh.V()).value()
//        << "  Min(" << FX1.name() << ") = " << min(FX1).value()
//        << "  Max(" << FX1.name() << ") = " << max(FX1).value()
//        << endl;

//	FX0 = FX0-F0*FVX;
//	FX0 = FX0*alpha1;
//    Info<< "FX0 = "
//       << FX0.weightedAverage(mesh.V()).value()
//        << "  Min(" << FX0.name() << ") = " << min(FX0).value()
//        << "  Max(" << FX0.name() << ") = " << max(FX0).value()
//        << endl;

    tmp<surfaceScalarField> talphaPhi;

	F3  =   max(F3, zero_F3);

	forAll(F3, cellI)
	{
	if (F2[cellI] == 0)
	F3[cellI]=0;
	}

 
    dimensionedScalar dimCorrFlux("dimCorrFlux", dimless/dimVelocity/dimArea, 1);
        talphaPhi  =  1.0*phi - 4.0/3.0*constant::mathematical::pi*F3Eqn.flux();
    dimensionedScalar dimCorrFlux2("dimCorrFlux", dimArea*dimVelocity, 1);


	alpha1 = 1.0-4.0/3.0*constant::mathematical::pi*F3;
	alpha1 =   max(alpha1, 0.);
        alpha2 = 1.0 - alpha1;


	rhoPhi = talphaPhi()*(rho1 - rho2) + phi*rho2;




    	rho = rho1*alpha1+rho2*alpha2;
	M0 = F0/alpha1;
	M1 = F1/alpha1;
	M2 = F2/alpha1;
	M3 = F3/alpha1;

}

