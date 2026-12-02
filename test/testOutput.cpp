/** Unit tests for Output modules of CRPropa
    Output
    TextOutput
    ParticleCollector
 */

#include "CRPropa.h"

#include "gtest/gtest.h"
#include <iostream>
#include <string>


#ifdef CRPROPA_HAVE_HDF5
#include <hdf5.h>
#endif

// compare two arrays (intead of using Google Mock)
// https://stackoverflow.com/a/10062016/6819103
template <typename T, size_t size>
::testing::AssertionResult ArraysMatch(const T (&expected)[size],
                                       const T (&actual)[size]) {
	for (size_t i(0); i < size; ++i) {
		if (expected[i] != actual[i]) {
			return ::testing::AssertionFailure()
			       << "array[" << i << "] (" << actual[i] << ") != expected["
			       << i << "] (" << expected[i] << ")";
		}
	}

	return ::testing::AssertionSuccess();
}

namespace crpropa {

//-- Output
TEST(Output, size) {
	Candidate c;
	Output output;
	for (int it = 0; it < 5; ++it, output.process(&c));

	EXPECT_EQ(output.size(), 5);
}

//-- TextOutput
TEST(TextOutput, printHeader_Trajectory1D) {
	Candidate c;
	TextOutput output(Output::Trajectory1D);

	::testing::internal::CaptureStdout();
	output.process(&c);
	std::string captured = testing::internal::GetCapturedStdout();

	EXPECT_EQ(captured.substr(0, captured.find("\n")), "#\ttime\tID\tE\tX");
}

TEST(TextOutput, printHeader_Event1D) {
	Candidate c;
	TextOutput output(Output::Event1D);

	::testing::internal::CaptureStdout();
	output.process(&c);
	std::string captured = testing::internal::GetCapturedStdout();

	EXPECT_EQ(captured.substr(0, captured.find("\n")), "#\tD\ttime\tID\tE\tID0\tE0");
}

TEST(TextOutput, printHeader_Trajectory3D) {
	Candidate c;
	TextOutput output(Output::Trajectory3D);

	::testing::internal::CaptureStdout();
	output.process(&c);
	std::string captured = testing::internal::GetCapturedStdout();

	EXPECT_EQ(captured.substr(0, captured.find("\n")), "#\tD\ttime\tID\tE\tX\tY\tZ\tPx\tPy\tPz");
}

TEST(TextOutput, printHeader_Event3D) {
	Candidate c;
	TextOutput output(Output::Event3D);

	::testing::internal::CaptureStdout();
	output.process(&c);
	std::string captured = testing::internal::GetCapturedStdout();

	EXPECT_EQ(captured.substr(0, captured.find("\n")), "#\tD\ttime\tID\tE\tX\tY\tZ\tPx\tPy\tPz\tID0\tE0\tX0\tY0\tZ0\tP0x\tP0y\tP0z");
}

TEST(TextOutput, printHeader_Custom) {
	Candidate c;
	TextOutput output(Output::Event1D);

	output.enable(Output::SerialNumberColumn);
	output.disable(Output::TrajectoryLengthColumn);
	output.set(Output::RedshiftColumn, false);
	output.enable(Output::CandidateTagColumn);
	output.enable(Output::TimeColumn);

	::testing::internal::CaptureStdout();
	output.process(&c);
	std::string captured = testing::internal::GetCapturedStdout();

	EXPECT_EQ(captured.substr(0, captured.find("\n")),
	          "#\ttime\tSN\tID\tE\tSN0\tID0\tE0\tSN1\ttag");
}

TEST(TextOutput, printProperty) {
	Candidate c;
	TextOutput output(Output::Event1D);
	output.disableAll();
	output.enableProperty("foo", 2.0, "Bar");

	::testing::internal::CaptureStdout();
	output.process(&c);
	std::string captured = testing::internal::GetCapturedStdout();

	// name in first line of header
	EXPECT_EQ(captured.substr(0, captured.find("\n")), "#\tfoo");
}

TEST(TextOutput, printHeader_Version) {
	Candidate c;
	TextOutput output(Output::Event1D);

	::testing::internal::CaptureStdout();
	output.process(&c);
	std::string captured = testing::internal::GetCapturedStdout();

	// length of the prefix is 19 chars
	size_t version_pos = captured.find("# CRPropa version: ") + 19;

	EXPECT_EQ(captured.substr(version_pos,
	                          captured.find("\n", version_pos) - version_pos),
	          g_GIT_DESC);
}

TEST(TextOutput, Event1DTimeTracksKineticEnergyVelocity) {
	const double kineticEnergy = mass_proton * c_squared;
	const double step = 1 * pc;

	ParticleState particle;
	particle.setId(nucleusId(1, 1));
	particle.setEnergy(kineticEnergy);
	particle.setPosition(Vector3d(0, 0, 0));
	particle.setDirection(Vector3d(1, 0, 0));

	Candidate candidate(particle);
	SimplePropagation propagation(step, step);
	propagation.process(&candidate);

	std::stringstream stream;
	TextOutput output(stream, Output::Event1D);

	output.setPrecision(17);

	output.setLengthScale(1.);
	output.setTimeScale(1.);
	output.setEnergyScale(1.);
	output.process(&candidate);

	std::istringstream lines(stream.str());
	std::string line;
	std::string dataLine;

	while (std::getline(lines, line)) {
		if (!line.empty() && line[0] != '#')
			dataLine = line;
	}

	ASSERT_FALSE(dataLine.empty());

	long double outputDistance = 0.;
	long double outputTime = 0.;
	int outputId = 0;
	int sourceId = 0;
	double outputEnergy = 0.;
	double sourceEnergy = 0.;

	std::istringstream data(dataLine);
	data >> outputDistance >> outputTime >> outputId >> outputEnergy >> sourceId >> sourceEnergy;

	ASSERT_FALSE(data.fail());

	const double gamma = 1. + kineticEnergy / (mass_proton * c_squared);
	const double expectedSpeed = c_light * std::sqrt(1. - 1. / (gamma * gamma));
	const double outputSpeed = static_cast<double>(outputDistance / outputTime);

	EXPECT_EQ(nucleusId(1, 1), outputId);
	EXPECT_EQ(nucleusId(1, 1), sourceId);
	EXPECT_NEAR(step, static_cast<double>(outputDistance), step * 1e-12);
	EXPECT_NEAR(kineticEnergy, outputEnergy, kineticEnergy * 1e-12);
	EXPECT_NEAR(kineticEnergy, sourceEnergy, kineticEnergy * 1e-12);
	EXPECT_NEAR(step / expectedSpeed, static_cast<double>(outputTime), (step / expectedSpeed) * 1e-12);
	EXPECT_NEAR(expectedSpeed, outputSpeed, expectedSpeed * 1e-12);
}

TEST(TextOutput, configurablePrecision) {
	std::stringstream stream;
	TextOutput output(stream);

	// Preserve the historical five-decimal output by default.
	EXPECT_EQ(5, output.getPrecision());

	// Allow full double-precision text output.
	output.setPrecision(17);
	EXPECT_EQ(17, output.getPrecision());

	// Clamp invalid negative values to zero.
	output.setPrecision(-3);
	EXPECT_EQ(0, output.getPrecision());
}


#ifndef CRPROPA_TESTS_SKIP_EXCEPTIONS
TEST(TextOutput, failOnIllegalOutputFile) {
	EXPECT_THROW(
	    TextOutput output("THIS_FOLDER_MUST_NOT_EXISTS_12345+/FILE.txt"),
	    std::runtime_error);
}
#endif

#ifdef CRPROPA_HAVE_HDF5
#ifndef CRPROPA_TESTS_SKIP_EXCEPTIONS
TEST(HDF5Output, failOnIllegalOutputFile) {
	HDF5Output out;
	// disable default error output of HDF5
	H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
	EXPECT_THROW(out.open("THIS_FOLDER_MUST_NOT_EXISTS_12345+/FILE.h5"),
	             std::runtime_error);
}
#endif
#endif

//-- ParticleCollector
TEST(ParticleCollector, size) {
	ref_ptr<Candidate> c = new Candidate();
	ParticleCollector output;

	for (int it = 0; it < 5; ++it, output.process(c))
		;

	EXPECT_EQ(output.size(), 5);
}

TEST(ParticleCollector, fetchItem) {
	ref_ptr<Candidate> c = new Candidate(nucleusId(1, 1), 1 * EeV);
	ParticleCollector output;

	output.process(c);

	EXPECT_EQ(output[0], c);
}

TEST(ParticleCollector, reprocess) {
	ref_ptr<Candidate> c = new Candidate(nucleusId(1, 1), 1 * EeV);
	ParticleCollector collector;
	ParticleCollector output;

	collector.process(c);
	collector.reprocess(&output);

	EXPECT_EQ(output[0], c);
}

TEST(ParticleCollector, dumpload) {
	ref_ptr<Candidate> c = new Candidate(nucleusId(1, 1), 1.234 * EeV);
	c->current.setPosition(Vector3d(1, 2, 3));
	c->current.setDirection(Vector3d(-1, -1, -1));
	c->setTrajectoryLength(1 * Mpc);
	c->setRedshift(2);
	c->setTime(3 * Myr);

	ParticleCollector input;
	ParticleCollector output;

	for (int i = 0; i <= 10; ++i) {
		input.process(c);
	}

	// Well, it would be nicer if we don't need to receate any file
	input.dump("ParticleCollector_DumpTest.txt");
	output.load("ParticleCollector_DumpTest.txt");

	EXPECT_EQ(input.size(), output.size());
	EXPECT_EQ(output[0]->current.getEnergy(), c->current.getEnergy());
	EXPECT_EQ(output[1]->getTrajectoryLength(), c->getTrajectoryLength());
	EXPECT_EQ(output[2]->current.getId(), c->current.getId());
	EXPECT_EQ(output[3]->getRedshift(), c->getRedshift());
	EXPECT_EQ(output[4]->getTime(), c->getTime());
}

// Just test if the trajectory is on a line for rectilinear propagation
TEST(ParticleCollector, getTrajectory) {
	int pos_x[10];
	int pos_x_expected[] = {9, 8, 7, 6, 5, 4, 3, 2, 1, 0};

	ParticleState p;
	p.setPosition(Vector3d(10, 0, 0));
	p.setDirection(Vector3d(-1, 0, 0));
	ref_ptr<Candidate> c = new Candidate(p);

	ref_ptr<ParticleCollector> output = new ParticleCollector();
	ref_ptr<ParticleCollector> trajectory = new ParticleCollector();
	trajectory->setClone(true);

	ref_ptr<ModuleList> sim = new ModuleList();
	sim->add(new SimplePropagation(1, 1));

	ref_ptr<Observer> obs = new Observer();
	obs->add(new Observer1D());
	obs->onDetection(output);
	sim->add(obs);

	sim->run(c);

	output->getTrajectory(sim, 0, trajectory);

	Vector3d pos;
	int i = 0;

	for (ParticleCollector::iterator itr = trajectory->begin();
	     itr != trajectory->end(); ++itr) {
		pos = (*(itr->get())).current.getPosition();
		pos_x[i] = pos.getX();
		++i;
	}

	EXPECT_TRUE(ArraysMatch(pos_x_expected, pos_x));
}

TEST(ParticleCollector, runModuleList) {
	ModuleList modules;
	modules.add(new SimplePropagation());
	modules.add(new MaximumTrajectoryLength(1 * Mpc));

	ParticleState p;
	p.setPosition(Vector3d(10, 0, 0));
	p.setDirection(Vector3d(-1, 0, 0));
	ref_ptr<Candidate> c = new Candidate(p);

	ref_ptr<ParticleCollector> collector = new ParticleCollector();

	collector->process(c);

	modules.setShowProgress(false);
	auto candidates = collector->getContainer();
	modules.run(&candidates);
}

int main(int argc, char **argv) {
	::testing::InitGoogleTest(&argc, argv);
	return RUN_ALL_TESTS();
}

} // namespace crpropa

#include <cstdio>

#ifdef CRPROPA_HAVE_HDF5
#include <hdf5.h>
#include "crpropa/module/HDF5Output.h"

namespace crpropa {

TEST(HDF5Output, splitClockPreservesSmallIncrements) {
    const char *filename = "test_split_clock.h5";
    Candidate c(22, 1 * TeV);
    const long double reference = 66705152425405952.L;
    c.setTime(reference);
    for (int i = 0; i < 65536; ++i)
        c.setCurrentStep(c_light / 65536.);

    {
        HDF5Output output(filename, Output::Event1D);
        output.setStoreTimeParts(true);
        // Deliberately use a non-SI scale for the legacy time column.
        output.setTimeScale(Myr);
        output.process(&c);
        output.close();
    }

    hid_t file = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
    ASSERT_GE(file, 0);
    hid_t ds = H5Dopen2(file, "CRPROPA3", H5P_DEFAULT);
    ASSERT_GE(ds, 0);

    struct ClockRow { double high; double low; };
    ClockRow row = {};
    hid_t type = H5Tcreate(H5T_COMPOUND, sizeof(ClockRow));
    ASSERT_GE(type, 0);
    ASSERT_GE(H5Tinsert(type, "time_hi",
                       HOFFSET(ClockRow, high), H5T_NATIVE_DOUBLE), 0);
    ASSERT_GE(H5Tinsert(type, "time_lo",
                       HOFFSET(ClockRow, low), H5T_NATIVE_DOUBLE), 0);
    ASSERT_GE(H5Dread(ds, type, H5S_ALL, H5S_ALL,
                     H5P_DEFAULT, &row), 0);

    hid_t attr = H5Aopen(ds, "TimePartsScale", H5P_DEFAULT);
    ASSERT_GE(attr, 0);
    double scale = 0.;
    ASSERT_GE(H5Aread(attr, H5T_NATIVE_DOUBLE, &scale), 0);
    EXPECT_DOUBLE_EQ(1., scale);

    const long double elapsed =
        (static_cast<long double>(row.high) - reference)
        + static_cast<long double>(row.low);
    EXPECT_NEAR(1., static_cast<double>(elapsed), 1e-10);

    H5Aclose(attr);
    H5Tclose(type);
    H5Dclose(ds);
    H5Fclose(file);
    std::remove(filename);
}

} // namespace crpropa
#endif
