#include "crpropa/Candidate.h"
#include "crpropa/ParticleID.h"
#include "crpropa/module/SimplePropagation.h"
#include "crpropa/module/PropagationBP.h"
#include "crpropa/module/PropagationCK.h"
#include "crpropa/magneticField/turbulentField/PlaneWaveTurbulence.h"

#include "gtest/gtest.h"

#include <string>
#include <iostream>

namespace crpropa {

TEST(testSimplePropagation, step) {
	double minStep = 20;
	double maxStep = 100;
	SimplePropagation propa(minStep, maxStep);

	ParticleState p;
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(0, 1, 0));

	Candidate c(p);
	c.setNextStep(10);

	propa.process(&c);

	EXPECT_EQ(minStep, c.getCurrentStep());
	EXPECT_EQ(maxStep, c.getNextStep());
	EXPECT_EQ(Vector3d(0,  0, 0), c.created.getPosition());
	EXPECT_EQ(Vector3d(0,  1, 0), c.created.getDirection());
	EXPECT_EQ(Vector3d(0,  0, 0), c.previous.getPosition());
	EXPECT_EQ(Vector3d(0,  1, 0), c.previous.getDirection());
	EXPECT_EQ(Vector3d(0, 20, 0), c.current.getPosition());
	EXPECT_EQ(Vector3d(0,  1, 0), c.current.getDirection());
}

TEST(testSimplePropagation, trajectoryLengthAndTimeTrackSpeed) {
	const double step = 1 * pc;
	SimplePropagation propa(step, step);

	const double energies[] = {1e0 * eV, 1e3 * eV, 1e6 * eV, 1e12 * eV, 100 * EeV};
	double previousSpeed = 0.;

	for (size_t i = 0; i < 5; i++) {
		ParticleState p;
		p.setId(nucleusId(1, 1));
		p.setEnergy(energies[i]);
		p.setPosition(Vector3d(0, 0, 0));
		p.setDirection(Vector3d(1, 0, 0));

		Candidate c(p);
		propa.process(&c);

		const double speed = c.getVelocity();
		const double measuredSpeed = c.getTrajectoryLength() / static_cast<double>(c.getTime());
		const long double kinetic = energies[i];
		const long double rest =
			static_cast<long double>(p.getMass()) * c_squared;
		const long double momentumTimesC =
			std::sqrt(kinetic * (kinetic + 2.L * rest));
		const double expectedSpeed = static_cast<double>(
			static_cast<long double>(c_light) * momentumTimesC
			/ (kinetic + rest));

		EXPECT_DOUBLE_EQ(step, c.getCurrentStep());
		EXPECT_DOUBLE_EQ(step, c.getTrajectoryLength());
		EXPECT_NEAR(expectedSpeed, speed, std::max(1e-6, expectedSpeed * 1e-12));
		EXPECT_NEAR(step / expectedSpeed, static_cast<double>(c.getTime()), static_cast<double>(c.getTime()) * 1e-12);
		EXPECT_NEAR(speed, measuredSpeed, std::max(1e-6, speed * 1e-12));
		EXPECT_GT(speed, previousSpeed);

		previousSpeed = speed;
	}

	EXPECT_LT(previousSpeed, c_light * (1 + 1e-14));
	EXPECT_GT(previousSpeed, c_light * (1 - 1e-12));
}

TEST(testPropagationCK, zeroField) {
	PropagationCK propa(new UniformMagneticField(Vector3d(0, 0, 0)));

	double minStep = 0.1 * kpc;
	propa.setMinimumStep(minStep);

	ParticleState p;
	p.setId(nucleusId(1, 1));
	p.setEnergy(100 * EeV);
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(0, 1, 0));
	Candidate c(p);
	c.setNextStep(0);

	propa.process(&c);

	EXPECT_DOUBLE_EQ(minStep, c.getCurrentStep());  // perform minimum step
	EXPECT_DOUBLE_EQ(5 * minStep, c.getNextStep());  // acceleration by factor 5
}

#ifndef CRPROPA_TESTS_SKIP_EXCEPTIONS
TEST(testPropagationCK, exceptions) {
	// minStep should be smaller than maxStep
	EXPECT_THROW(PropagationCK propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)), 0.42, 10 , 0), std::runtime_error);
	// Too large tolerance: tolerance should be between 0 and 1
	EXPECT_THROW(PropagationCK propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)), 42., 10 * kpc , 20 * kpc), std::runtime_error);

	PropagationCK propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)));

	// set maximum step, so that it can be tested what happens if a larger minStep is set.
	propa.setMaximumStep(1 * Mpc);

	// this tests _that_ the expected exception is thrown
	EXPECT_THROW(propa.setTolerance(2.), std::runtime_error);
	EXPECT_THROW(propa.setMinimumStep(-1.), std::runtime_error);
	EXPECT_THROW(propa.setMinimumStep(2 * Mpc), std::runtime_error);

	// set minimum step, so that it can be tested what happens if a smaller maxStep is set.
	propa.setMinimumStep(0.5 * Mpc);

	EXPECT_THROW(propa.setMaximumStep(0.1 * Mpc), std::runtime_error);
}
#endif

TEST(testPropagationCK, constructor) {
	// Test construction and parameters
	ref_ptr<MagneticField> bField = new UniformMagneticField(Vector3d(0, 0, 1 * nG));

	double minStep = 1.;
	double maxStep = 100.;
	double tolerance = 0.01;

	PropagationCK propa(bField, tolerance, minStep, maxStep);

	EXPECT_EQ(minStep, propa.getMinimumStep());
	EXPECT_EQ(maxStep, propa.getMaximumStep());
	EXPECT_EQ(tolerance, propa.getTolerance());
	EXPECT_EQ(bField, propa.getField());

	// Update parameters
	minStep = 10.;
	maxStep = 10.;
	propa.setTolerance(0.0001);
	bField = new UniformMagneticField(Vector3d(10 * nG, 0, 1 * nG));

	propa.setTolerance(tolerance);
	propa.setMinimumStep(minStep);
	propa.setMaximumStep(maxStep);
	propa.setField(bField);

	EXPECT_EQ(minStep, propa.getMinimumStep());
	EXPECT_EQ(maxStep, propa.getMaximumStep());
	EXPECT_EQ(tolerance, propa.getTolerance());
	EXPECT_EQ(bField, propa.getField());

	// The propagation should be initialized with the default constructor
	PropagationCK propaCKField(bField);
	EXPECT_EQ(propaCKField.getMaximumStep(), 1 * Gpc);
}


// Test if the step size is reduced correctly if the error is too large with respect to the tolerance: r > 1
TEST(testPropagationCK, reduceStep) {
	PropagationCK propa(new UniformMagneticField(Vector3d(0, 0, 100 * nG)));

	double minStep = 0.1 * kpc;
	double maxStep = 1 * Gpc;
	propa.setMinimumStep(minStep);
	propa.setMaximumStep(maxStep);
	// small tolerance leads to large values of r
	propa.setTolerance(1e-15);

	ParticleState p;
	p.setId(nucleusId(1, 1));
	p.setEnergy(100 * TeV);
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(0, 1, 0));
	Candidate c(p);
	// large step leads to large errors and thus in combination with the low tolerance to high values of r
	c.setNextStep(maxStep);

	propa.process(&c);

	// adaptive algorithm should propagate particle with minimum step size due to the low value for the tolerance
	EXPECT_DOUBLE_EQ(minStep, c.getCurrentStep());  // perform minimum step because of large r due to small tolerance
	EXPECT_DOUBLE_EQ(minStep, c.getNextStep());  // stay at minimum step because of large r due to small tolerance
}


// Test if the step size is increased correctly if the error is small with respect to the tolerance: r < 1
TEST(testPropagationCK, increaseStep) {
	PropagationCK propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)));

	double minStep = 0.001 * pc;
	double maxStep = 3.125 * pc;
	propa.setMinimumStep(minStep);
	propa.setMaximumStep(maxStep);
	// large tolerance leads to small values of r. Consequently, the step size can be increased.
	propa.setTolerance(0.9);

	ParticleState p;
	p.setId(nucleusId(1, 1));
	p.setEnergy(100 * EeV);
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(0, 1, 0));
	Candidate c(p);

	// each step the step size can be increased by a factor of 5.
	for (int i = 1; i < 6; i++){
		propa.process(&c);
		EXPECT_DOUBLE_EQ(minStep*pow(5, i) / pc, c.getNextStep()/pc);
	}
	// after 5 steps the maxStep is reached. The current step is, however, less.
	EXPECT_DOUBLE_EQ(maxStep/pc/5., c.getCurrentStep()/pc);
	EXPECT_DOUBLE_EQ(maxStep/pc, c.getNextStep()/pc);
}


TEST(testPropagationCK, proton) {
	PropagationCK propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)));

	double minStep = 0.1 * kpc;
	propa.setMinimumStep(minStep);

	ParticleState p;
	p.setId(nucleusId(1, 1));
	p.setEnergy(100 * EeV);
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(0, 1, 0));
	Candidate c(p);
	c.setNextStep(0);

	propa.process(&c);

	EXPECT_DOUBLE_EQ(minStep, c.getCurrentStep());  // perform minimum step
	EXPECT_DOUBLE_EQ(5 * minStep, c.getNextStep());  // acceleration by factor 5
}


// Test the numerical results for parallel magnetic field lines along the z-axis
TEST(testPropagationCK, gyration) {
	PropagationCK propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)));

	double step = 10. * Mpc;  // gyroradius is 108.1 Mpc
	propa.setMaximumStep(step);
	propa.setMinimumStep(step);


	ParticleState p;
	p.setId(nucleusId(1, 1));
	p.setEnergy(100 * EeV);
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(1, 1, 1));
	Candidate c(p);
	c.setNextStep(0);
	propa.process(&c);

	double dirX = c.current.getDirection().x;
	double dirY = c.current.getDirection().y;
	double dirZ = c.current.getDirection().z;
	double posZ = c.current.getPosition().z;

	// Test if the analytical solution is achieved for the components of the momentum with the CK method as expected in
	// the background magnetic field.
	double precision = 1e-7;
	double expected = 2 / 3.;
	EXPECT_NEAR(expected, dirX * dirX + dirY * dirY, expected * precision);  // constant momentum in the plane perpendicular to background magnetic field field
	expected = 1 / 3.;
	EXPECT_NEAR(expected, dirZ * dirZ, expected * precision);  // constant momentum parallel to the background magnetic field
	expected = step * step / 3.;
	EXPECT_NEAR(expected, posZ * posZ, expected * precision);  // constant velocity parallel to the background magnetic field

	// Nine new steps to have finally propagated the particle ten times
	for (int i = 0; i < 9; i++){
		propa.process(&c);
	}

	dirX = c.current.getDirection().x;
	dirY = c.current.getDirection().y;
	dirZ = c.current.getDirection().z;
	posZ = c.current.getPosition().z;

	// Compare the numerical solutions after ten steps with the analytical solution of the trajectories
	expected = 2 / 3.;
	EXPECT_NEAR(expected, dirX * dirX + dirY * dirY, expected * precision);  // constant momentum in the plane perpendicular to background magnetic field field
	expected = 1 / 3.;
	EXPECT_NEAR(expected, dirZ * dirZ, expected * precision);  // constant momentum parallel to the background magnetic field
	expected = 100 * step * step / 3.;
	EXPECT_NEAR(expected, posZ * posZ, expected * precision);  // constant velocity parallel to the background magnetic field
}


TEST(testPropagationCK, neutron) {
	PropagationCK propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)));
	propa.setMinimumStep(1 * kpc);
	propa.setMaximumStep(42 * Mpc);

	ParticleState p;
	p.setId(nucleusId(1, 0));
	p.setEnergy(100 * EeV);
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(0, 1, 0));
	Candidate c(p);

	propa.process(&c);

	EXPECT_DOUBLE_EQ(1 * kpc, c.getCurrentStep());
	EXPECT_DOUBLE_EQ(42 * Mpc, c.getNextStep());
	EXPECT_EQ(Vector3d(0, 1 * kpc, 0), c.current.getPosition());
	EXPECT_EQ(Vector3d(0, 1, 0), c.current.getDirection());
}


TEST(testPropagationBP, zeroField) {
	PropagationBP propa(new UniformMagneticField(Vector3d(0, 0, 0)), 1 * kpc);

	double minStep = 0.1 * kpc;
	propa.setMinimumStep(minStep);
	propa.setTolerance(0.42);

	ParticleState p;
	p.setId(nucleusId(1, 1));
	p.setEnergy(100 * EeV);
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(0, 1, 0));
	Candidate c(p);
	c.setNextStep(0);

	propa.process(&c);

	EXPECT_DOUBLE_EQ(minStep, c.getCurrentStep());  // perform minimum step
	EXPECT_DOUBLE_EQ(5 * minStep, c.getNextStep());  // acceleration by factor 5
}

#ifndef CRPROPA_TESTS_SKIP_EXCEPTIONS
TEST(testPropagationBP, exceptions) {
	// minStep should be smaller than maxStep
	EXPECT_THROW(PropagationBP propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)), 0.42, 10 , 0), std::runtime_error);
	// Too large tolerance: tolerance should be between 0 and 1
	EXPECT_THROW(PropagationBP propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)), 42., 10 * kpc , 20 * kpc), std::runtime_error);

	PropagationBP propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)));

	// set maximum step, so that it can be tested what happens if a larger minStep is set.
	propa.setMaximumStep(1 * Mpc);

	// this tests _that_ the expected exception is thrown
	EXPECT_THROW(propa.setTolerance(2.), std::runtime_error);
	EXPECT_THROW(propa.setMinimumStep(-1.), std::runtime_error);
	EXPECT_THROW(propa.setMinimumStep(2 * Mpc), std::runtime_error);

	// set minimum step, so that it can be tested what happens if a smaller maxStep is set.
	propa.setMinimumStep(0.5 * Mpc);

	EXPECT_THROW(propa.setMaximumStep(0.1 * Mpc), std::runtime_error);
}
#endif


TEST(testPropagationBP, constructor) {
	// Test construction and parameters
	ref_ptr<MagneticField> bField = new UniformMagneticField(Vector3d(0, 0, 1 * nG));

	double minStep = 1.;
	double maxStep = 100.;
	double tolerance = 0.01;

	PropagationBP propa(bField, tolerance, minStep, maxStep);

	EXPECT_EQ(minStep, propa.getMinimumStep());
	EXPECT_EQ(maxStep, propa.getMaximumStep());
	EXPECT_EQ(tolerance, propa.getTolerance());
	EXPECT_EQ(bField, propa.getField());

	// Update parameters
	minStep = 10.;
	maxStep = 10.;
	propa.setTolerance(0.0001);
	bField = new UniformMagneticField(Vector3d(10 * nG, 0, 1 * nG));

	propa.setTolerance(tolerance);
	propa.setMinimumStep(minStep);
	propa.setMaximumStep(maxStep);
	propa.setField(bField);

	EXPECT_EQ(minStep, propa.getMinimumStep());
	EXPECT_EQ(maxStep, propa.getMaximumStep());
	EXPECT_EQ(tolerance, propa.getTolerance());
	EXPECT_EQ(bField, propa.getField());

	// Test the fixed step size version of the Boris push
	minStep = 10. * kpc;
	PropagationBP propaBP(bField, minStep);
	EXPECT_EQ(propaBP.getMaximumStep(), propaBP.getMaximumStep());

	// The propagation should be initialized with the default constructor
	PropagationBP propaBPField(bField);
	EXPECT_EQ(propaBPField.getMaximumStep(), 1 * kpc);
}


// Test if the step size is reduced correctly if the error is too large with respect to the tolerance: r > 1
TEST(testPropagationBP, reduceStep) {
	PropagationBP propa(new UniformMagneticField(Vector3d(0, 0, 100 * nG)), 1 * kpc);

	double minStep = 0.1 * kpc;
	double maxStep = 1 * Gpc;
	propa.setMinimumStep(minStep);
	propa.setMaximumStep(maxStep);
	// small tolerance leads to large values of r
	propa.setTolerance(1e-15);

	ParticleState p;
	p.setId(nucleusId(1, 1));
	p.setEnergy(100 * TeV);
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(0, 1, 0));
	Candidate c(p);
	// large step leads to large errors and thus in combination with the low tolerance to high values of r
	c.setNextStep(maxStep);

	propa.process(&c);

	// adaptive algorithm should propagate particle with minimum step size due to the low value for the tolerance
	EXPECT_DOUBLE_EQ(minStep, c.getCurrentStep());  // perform minimum step because of large r due to small tolerance
	EXPECT_DOUBLE_EQ(minStep, c.getNextStep());  // stay at minimum step because of large r due to small tolerance
}


// Test if the step size is increased correctly if the error is small with respect to the tolerance: r < 1
TEST(testPropagationBP, increaseStep) {
	PropagationBP propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)), 1 * kpc);

	double minStep = 0.001 * pc;
	double maxStep = 3.125 * pc;
	propa.setMinimumStep(minStep);
	propa.setMaximumStep(maxStep);
	// large tolerance leads to small values of r. Consequently, the step size can be increased.
	propa.setTolerance(0.9);

	ParticleState p;
	p.setId(nucleusId(1, 1));
	p.setEnergy(100 * EeV);
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(0, 1, 0));
	Candidate c(p);

	// each step the step size can be increased by a factor of 5.
	for (int i = 1; i < 6; i++){
		propa.process(&c);
		EXPECT_DOUBLE_EQ(minStep*pow(5, i) / pc, c.getNextStep()/pc);
	}
	// after 5 steps the maxStep is reached. The current step is, however, less.
	EXPECT_DOUBLE_EQ(maxStep/pc/5., c.getCurrentStep()/pc);
	EXPECT_DOUBLE_EQ(maxStep/pc, c.getNextStep()/pc);
}


TEST(testPropagationBP, proton) {
	PropagationBP propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)));

	double step = 0.01 * kpc;
	propa.setMinimumStep(step);
	propa.setMaximumStep(10*step);
	propa.setTolerance(0.00001);

	ParticleState p;
	p.setId(nucleusId(1, 1));
	p.setEnergy(100 * EeV);
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(0, 1, 0));
	Candidate c(p);
	c.setNextStep(0);

	propa.process(&c);

	EXPECT_DOUBLE_EQ(step, c.getCurrentStep());  // perform step
	EXPECT_DOUBLE_EQ(5 * step, c.getNextStep());  // acceleration by factor 5
}


// Test the numerical results for parallel magnetic field lines along the z-axis
TEST(testPropagationBP, gyration) {
	PropagationBP propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)));

	double step = 10. * Mpc;  // gyroradius is 108.1 Mpc
	propa.setMaximumStep(step);
	propa.setMinimumStep(step);


	ParticleState p;
	p.setId(nucleusId(1, 1));
	p.setEnergy(100 * EeV);
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(1, 1, 1));
	Candidate c(p);
	c.setNextStep(0);
	propa.process(&c);

	double dirX = c.current.getDirection().x;
	double dirY = c.current.getDirection().y;
	double dirZ = c.current.getDirection().z;
	double posZ = c.current.getPosition().z;

	// Test if the analytical solution is achieved for the components of the momentum with the Boris push as expected in
	// the background magnetic field.
	EXPECT_DOUBLE_EQ(2 / 3., dirX * dirX + dirY * dirY);  // constant momentum in the perpendicular plane to background magnetic field field
	EXPECT_DOUBLE_EQ(1 / 3., dirZ * dirZ);  // constant momentum parallel to the background magnetic field
	EXPECT_DOUBLE_EQ( step * step / 3., posZ * posZ);  // constant velocity parallel to the background magnetic field

	// Nine new steps to have finally propagated the particle ten times
	for (int i = 0; i < 9; i++){
		propa.process(&c);
	}

	dirX = c.current.getDirection().x;
	dirY = c.current.getDirection().y;
	dirZ = c.current.getDirection().z;
	posZ = c.current.getPosition().z;

	// Compare the numerical solutions after ten steps with the analytical solution of the trajectories
	EXPECT_DOUBLE_EQ(2 / 3., dirX * dirX + dirY * dirY);  // constant momentum in the perpendicular plane to background magnetic field field
	EXPECT_DOUBLE_EQ(1 / 3., dirZ * dirZ);  // constant momentum parallel to the background magnetic field
	EXPECT_DOUBLE_EQ(100 * step * step / 3., posZ * posZ);  // constant velocity parallel to the background magnetic field
}


// Test the that the optimization for fixed step sizes works
TEST(testPropagationBP, fixedStepOptimization) {
	// particle 1 with fixed step sizes
	double fixed_step = pc;
	PropagationBP propa1(new PlaneWaveTurbulence(TurbulenceSpectrum(gauss, pc, 100*pc), 10, 1), fixed_step);
	ParticleState p1;
	p1.setId(nucleusId(1, 1));
	p1.setEnergy(100 * EeV);
	p1.setPosition(Vector3d(0, 0, 0));
	p1.setDirection(Vector3d(1, 1, 1));
	Candidate c1(p1);
	c1.setNextStep(0);
	// Nine new steps to have finally propagated the particle ten times
	for (int i = 0; i < 9; i++){
		propa1.process(&c1);
	}

	// particle 2 with different min and max steps. The tolerance is chosen such that particle 2 will be
	// propagated with the same step as particle 1, however not using the optimization for fixed step sizes
	double tolerance = 1;
	PropagationBP propa2(new PlaneWaveTurbulence(TurbulenceSpectrum(gauss, pc, 100*pc), 10, 1), tolerance, fixed_step, 1.1*fixed_step);
	ParticleState p2;
	p2.setId(nucleusId(1, 1));
	p2.setEnergy(100 * EeV);
	p2.setPosition(Vector3d(0, 0, 0));
	p2.setDirection(Vector3d(1, 1, 1));
	Candidate c2(p2);
	c1.setNextStep(0);
	// Nine new steps to have finally propagated the particle ten times
	for (int i = 0; i < 9; i++){
		propa2.process(&c2);
	}

	EXPECT_DOUBLE_EQ(c1.current.getDirection().x, c2.current.getDirection().x);
	EXPECT_DOUBLE_EQ(c1.current.getDirection().y, c2.current.getDirection().y);
	EXPECT_DOUBLE_EQ(c1.current.getDirection().z, c2.current.getDirection().z);
	EXPECT_DOUBLE_EQ(c1.current.getPosition().x, c2.current.getPosition().x);
	EXPECT_DOUBLE_EQ(c1.current.getPosition().y, c2.current.getPosition().y);
	EXPECT_DOUBLE_EQ(c1.current.getPosition().z, c2.current.getPosition().z);
}


TEST(testPropagationBP, neutron) {
	PropagationBP propa(new UniformMagneticField(Vector3d(0, 0, 1 * nG)));

	propa.setMinimumStep(1 * kpc);
	propa.setMaximumStep(1 * kpc);

	ParticleState p;
	p.setId(nucleusId(1, 0));
	p.setEnergy(100 * EeV);
	p.setPosition(Vector3d(0, 0, 0));
	p.setDirection(Vector3d(0, 1, 0));
	Candidate c(p);

	propa.process(&c);

	EXPECT_DOUBLE_EQ(1 * kpc, c.getCurrentStep());
	EXPECT_DOUBLE_EQ(1 * kpc, c.getNextStep());
	EXPECT_EQ(Vector3d(0, 1 * kpc, 0), c.current.getPosition());
	EXPECT_EQ(Vector3d(0, 1, 0), c.current.getDirection());
}

TEST(testPropagationBP, electronLarmorRadiusLowEnergy) {
	const double Bz = 1e-3 * nG;
	const double energies[] = {
		1e0 * eV,
		1e1 * eV,
		1e2 * eV,
		1e3 * eV,
		1e4 * eV,
		1e5 * eV,
		1e6 * eV,
		1e8 * eV,
		1e10 * eV
	};

	for (size_t i = 0; i < 9; i++) {
		ParticleState p;
		p.setId(11); // electron
		p.setEnergy(energies[i]);
		p.setPosition(Vector3d(0, 0, 0));
		p.setDirection(Vector3d(1, 0, 0));

		const double expectedRadius = p.getMomentum().getR() / (std::fabs(p.getCharge()) * Bz);
		const double step = expectedRadius / 500.;
		const size_t nSteps = 100;

		PropagationBP propa(new UniformMagneticField(Vector3d(0, 0, Bz)), step);
		Candidate c(p);

		for (size_t j = 0; j < nSteps; j++)
			propa.process(&c);

		const Vector3d pos = c.current.getPosition();
		const double measuredRadius = (pos.x * pos.x + pos.y * pos.y) / (2. * std::fabs(pos.y));
		const double measuredSpeed = c.getTrajectoryLength() / static_cast<double>(c.getTime());

		EXPECT_NEAR(expectedRadius, measuredRadius, expectedRadius * 1e-4);
		EXPECT_NEAR(nSteps * step, c.getTrajectoryLength(), nSteps * step * 1e-14);
		EXPECT_NEAR(c.getVelocity(), measuredSpeed, c.getVelocity() * 1e-12);
	}
}

int main(int argc, char **argv) {
	::testing::InitGoogleTest(&argc, argv);
	return RUN_ALL_TESTS();
}

} // namespace crpropa


namespace crpropa {

TEST(testSimplePropagation, smallStepsAtLargePosition) {
    const double origin = 1e16;
    Candidate c(22, 1 * TeV, Vector3d(origin, 0., 0.),
                Vector3d(1., 0., 0.));
    SimplePropagation propagation(1., 1.);
    for (int i = 0; i < 1024; ++i)
        propagation.process(&c);
    EXPECT_DOUBLE_EQ(origin + 1024., c.current.getPosition().x);
    EXPECT_DOUBLE_EQ(0., c.current.getPosition().y);
    EXPECT_DOUBLE_EQ(0., c.current.getPosition().z);
}

TEST(testPropagationCK, neutralSmallStepsAtLargePosition) {
    const double origin = 1e16;
    Candidate c(22, 1 * TeV, Vector3d(origin, 0., 0.),
                Vector3d(1., 0., 0.));
    PropagationCK propagation(
        new UniformMagneticField(Vector3d(0., 0., 0.)),
        1e-8, 1., 1.);
    for (int i = 0; i < 1024; ++i)
        propagation.process(&c);
    EXPECT_DOUBLE_EQ(origin + 1024., c.current.getPosition().x);
    EXPECT_DOUBLE_EQ(0., c.current.getPosition().y);
    EXPECT_DOUBLE_EQ(0., c.current.getPosition().z);
}

TEST(testPropagationCK, chargedSmallStepsAtLargePosition) {
    const double origin = 1e16;
    Candidate c(11, 1 * TeV, Vector3d(origin, 0., 0.),
                Vector3d(1., 0., 0.));
    PropagationCK propagation(
        new UniformMagneticField(Vector3d(0., 0., 0.)),
        1e-8, 1., 1.);
    for (int i = 0; i < 1024; ++i)
        propagation.process(&c);
    EXPECT_DOUBLE_EQ(origin + 1024., c.current.getPosition().x);
    EXPECT_DOUBLE_EQ(0., c.current.getPosition().y);
    EXPECT_DOUBLE_EQ(0., c.current.getPosition().z);
}

} // namespace crpropa


namespace crpropa {

void checkBPSmallPositionIncrements(int id) {
    for (int adaptive = 0; adaptive < 2; ++adaptive) {
        SCOPED_TRACE(adaptive);
        const double origin = 1e16;
        Candidate c(id, 1 * TeV, Vector3d(origin, 0., 0.),
                    Vector3d(1., 0., 0.));
        ref_ptr<MagneticField> field =
            new UniformMagneticField(Vector3d(0., 0., 0.));
        PropagationBP propagation(field, 1.);
        if (adaptive)
            propagation = PropagationBP(field, 1e-4, 1., 2.);

        for (int i = 0; i < 1024; ++i) {
            c.setNextStep(1.);
            propagation.process(&c);
        }

        EXPECT_DOUBLE_EQ(origin + 1024., c.current.getPosition().x);
        EXPECT_DOUBLE_EQ(0., c.current.getPosition().y);
        EXPECT_DOUBLE_EQ(0., c.current.getPosition().z);
        EXPECT_DOUBLE_EQ(1024., c.getTrajectoryLength());
    }
}

TEST(testPropagationBP, neutralSmallStepsAtLargePositionBP) {
    checkBPSmallPositionIncrements(22);
}

TEST(testPropagationBP, chargedSmallStepsAtLargePositionBP) {
    checkBPSmallPositionIncrements(nucleusId(1, 1));
}

} // namespace crpropa
