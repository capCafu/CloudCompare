//##########################################################################
//#                                                                        #
//#              CLOUDCOMPARE PLUGIN: qMultiScanRegistration               #
//#                                                                        #
//#  This program is free software; you can redistribute it and/or modify  #
//#  it under the terms of the GNU General Public License as published by  #
//#  the Free Software Foundation; version 2 or later of the License.      #
//#                                                                        #
//#  This program is distributed in the hope that it will be useful,       #
//#  but WITHOUT ANY WARRANTY; without even the implied warranty of        #
//#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the          #
//#  GNU General Public License for more details.                          #
//#                                                                        #
//##########################################################################

#include "MultiScanRegistration.h"

//CCCoreLib
#include <PointCloud.h>

//Qt
#include <QTest>

//system
#include <memory>
#include <random>

using namespace MultiScan;

namespace
{
	//! Planar patch of the synthetic scene: origin + u * a + v * b (u, v in [0, 1])
	struct Patch
	{
		Eigen::Vector3d origin;
		Eigen::Vector3d a;
		Eigen::Vector3d b;
	};

	//! A courtyard: floor, walls and a few boxes
	std::vector<Patch> Scene()
	{
		std::vector<Patch> patches;

		//floor
		patches.push_back({ { -15, -15, 0 }, { 30, 0, 0 }, { 0, 30, 0 } });

		//walls (4 m high)
		const Eigen::Vector3d up(0, 0, 4);
		patches.push_back({ { -15, -15, 0 }, { 30, 0, 0 }, up });
		patches.push_back({ { -15,  15, 0 }, { 30, 0, 0 }, up });
		patches.push_back({ { -15, -15, 0 }, { 0, 30, 0 }, up });
		patches.push_back({ {  15, -15, 0 }, { 0, 30, 0 }, up });

		//boxes (with different orientations)
		struct Box { Eigen::Vector3d center; double yaw; Eigen::Vector3d size; };
		const Box boxes[] = {	{ {  4,  3, 0 }, 0.3, { 2.0, 1.0, 1.5 } },
								{ { -5,  6, 0 }, 1.1, { 1.0, 3.0, 2.5 } },
								{ { -6, -4, 0 }, 0.7, { 2.5, 2.5, 1.0 } },
								{ {  7, -7, 0 }, 2.0, { 1.5, 1.0, 3.0 } },
								{ {  0, -9, 0 }, 0.0, { 3.0, 1.0, 2.0 } },
								{ { 10,  9, 0 }, 0.5, { 1.0, 1.0, 1.0 } } };

		for (const Box& box : boxes)
		{
			const Eigen::Matrix3d R = Eigen::AngleAxisd(box.yaw, Eigen::Vector3d::UnitZ()).toRotationMatrix();
			const Eigen::Vector3d x = R * Eigen::Vector3d(box.size.x(), 0, 0);
			const Eigen::Vector3d y = R * Eigen::Vector3d(0, box.size.y(), 0);
			const Eigen::Vector3d z(0, 0, box.size.z());
			const Eigen::Vector3d corner = box.center - x / 2 - y / 2;

			patches.push_back({ corner, x, z });
			patches.push_back({ corner + y, x, z });
			patches.push_back({ corner, y, z });
			patches.push_back({ corner + x, y, z });
			patches.push_back({ corner + z, x, y });
		}

		return patches;
	}

	struct SyntheticScan
	{
		std::unique_ptr<CCCoreLib::PointCloud> cloud;
		std::vector<Eigen::Vector3d> truePoints;
		Eigen::Isometry3d misalignment;
	};

	//! Samples the scene around a scanner position, then misaligns the scan
	SyntheticScan MakeScan(	const std::vector<Patch>& scene,
							const Eigen::Vector3d& position,
							double range,
							double density,
							double noise,
							const Eigen::Isometry3d& misalignment,
							bool withNormals,
							std::mt19937& gen)
	{
		std::uniform_real_distribution<double> unit(0.0, 1.0);
		std::normal_distribution<double> gaussian(0.0, noise);

		SyntheticScan scan;
		scan.cloud = std::make_unique<CCCoreLib::PointCloud>();
		scan.misalignment = misalignment;

		std::vector<Eigen::Vector3d> normals;
		for (const Patch& patch : scene)
		{
			const Eigen::Vector3d normal = patch.a.cross(patch.b).normalized();
			const unsigned count = static_cast<unsigned>(patch.a.cross(patch.b).norm() * density);
			for (unsigned k = 0; k < count; ++k)
			{
				const Eigen::Vector3d P = patch.origin + unit(gen) * patch.a + unit(gen) * patch.b;
				if ((P - position).norm() > range)
				{
					continue;
				}
				scan.truePoints.push_back(P);
				normals.push_back(normal);
			}
		}

		const unsigned pointCount = static_cast<unsigned>(scan.truePoints.size());
		scan.cloud->reserve(pointCount);
		if (withNormals)
		{
			scan.cloud->reserveNormals(pointCount);
		}
		for (unsigned i = 0; i < pointCount; ++i)
		{
			const Eigen::Vector3d noisy = scan.truePoints[i] + gaussian(gen) * normals[i];
			const Eigen::Vector3d P = misalignment * noisy;
			scan.cloud->addPoint(CCVector3(static_cast<PointCoordinateType>(P.x()), static_cast<PointCoordinateType>(P.y()), static_cast<PointCoordinateType>(P.z())));
			if (withNormals)
			{
				const Eigen::Vector3d N = misalignment.linear() * normals[i];
				scan.cloud->addNormal(CCVector3(static_cast<PointCoordinateType>(N.x()), static_cast<PointCoordinateType>(N.y()), static_cast<PointCoordinateType>(N.z())));
			}
		}

		return scan;
	}

	Eigen::Isometry3d RandomMisalignment(std::mt19937& gen, double maxTranslation, double maxAngle_deg)
	{
		std::uniform_real_distribution<double> unit(-1.0, 1.0);
		Eigen::Isometry3d T = Eigen::Isometry3d::Identity();
		T.linear() = Eigen::AngleAxisd(maxAngle_deg * M_PI / 180 * unit(gen), Eigen::Vector3d(unit(gen), unit(gen), unit(gen)).normalized()).toRotationMatrix();
		T.translation() = maxTranslation * Eigen::Vector3d(unit(gen), unit(gen), unit(gen));
		return T;
	}

	//! Max distance between the registered points and their true position
	double MaxError(const SyntheticScan& scan, const Eigen::Isometry3d& transformation)
	{
		const Eigen::Isometry3d total = transformation * scan.misalignment;
		double maxError = 0.0;
		for (const Eigen::Vector3d& P : scan.truePoints)
		{
			maxError = std::max(maxError, (total * P - P).norm());
		}
		return maxError;
	}

	//! Scanner positions around the courtyard
	std::vector<Eigen::Vector3d> ScannerPositions(unsigned count)
	{
		std::vector<Eigen::Vector3d> positions;
		for (unsigned k = 0; k < count; ++k)
		{
			const double angle = 2 * M_PI * k / count;
			positions.emplace_back(9 * std::cos(angle), 9 * std::sin(angle), 1.5);
		}
		return positions;
	}
}

class TestMultiScanRegistration : public QObject
{
	Q_OBJECT

private:

	//! Registers 8 misaligned scans around the courtyard, and returns the max error before and after
	void registerCourtyard(bool withNormals, double& maxInitialError, double& maxFinalError)
	{
		std::mt19937 gen(withNormals ? 1 : 2);
		const std::vector<Patch> scene = Scene();

		std::vector<SyntheticScan> scans;
		std::vector<CCCoreLib::GenericIndexedCloudPersist*> clouds;
		for (const Eigen::Vector3d& position : ScannerPositions(8))
		{
			//the first scan is the reference
			const Eigen::Isometry3d misalignment = (scans.empty() ? Eigen::Isometry3d::Identity() : RandomMisalignment(gen, 0.05, 0.5));
			scans.push_back(MakeScan(scene, position, 12.0, 50.0, 0.002, misalignment, withNormals, gen));
			clouds.push_back(scans.back().cloud.get());
		}

		maxInitialError = 0.0;
		for (const SyntheticScan& scan : scans)
		{
			maxInitialError = std::max(maxInitialError, MaxError(scan, Eigen::Isometry3d::Identity()));
		}

		Parameters params;
		params.voxelSize = 0.5;
		params.minOverlap = 0.2;
		params.referenceIndex = 0;

		Result result;
		std::string error;
		QVERIFY2(Register(clouds, params, result, error), error.c_str());

		QCOMPARE(result.transformations.size(), scans.size());
		QVERIFY(result.transformations[0].isApprox(Eigen::Isometry3d::Identity()));

		unsigned registeredPairs = 0;
		for (const PairResult& pair : result.pairs)
		{
			if (pair.registered)
			{
				++registeredPairs;
			}
		}
		QVERIFY(registeredPairs >= scans.size()); //at least a loop

		maxFinalError = 0.0;
		for (size_t s = 0; s < scans.size(); ++s)
		{
			QVERIFY(result.linked[s]);
			maxFinalError = std::max(maxFinalError, MaxError(scans[s], result.transformations[s]));
		}

		qInfo("%u pairs, %u iterations, max error %.1f mm -> %.2f mm",
			  registeredPairs, result.optimization.iterations, maxInitialError * 1000, maxFinalError * 1000);
	}

	//! Synthetic pairwise registration between two poses (close to the identity)
	PairResult SyntheticPair(unsigned model, unsigned data, const std::vector<Eigen::Isometry3d>& truth, std::mt19937& gen)
	{
		std::uniform_real_distribution<double> unit(-1.0, 1.0);

		PairResult pair;
		pair.model = model;
		pair.data = data;
		pair.registered = true;
		pair.transformation = truth[model].inverse() * truth[data] * RandomMisalignment(gen, 0.0005, 0.002);

		//overlapping points in a 10 m cube
		for (int k = 0; k < 100; ++k)
		{
			const Eigen::Vector3d p(5 * unit(gen), 5 * unit(gen), 5 * unit(gen));
			Eigen::Matrix3d pHat;
			pHat << 0.0, -p.z(), p.y(), p.z(), 0.0, -p.x(), -p.y(), p.x(), 0.0;

			Matrix6d A;
			A << Eigen::Matrix3d::Identity(), -pHat, pHat, -pHat * pHat;
			pair.displacement += A / 100;
		}
		pair.information = pair.displacement * 100 / (0.002 * 0.002);

		return pair;
	}

	std::vector<Eigen::Isometry3d> SyntheticPoses(unsigned count, std::mt19937& gen)
	{
		std::vector<Eigen::Isometry3d> poses{ Eigen::Isometry3d::Identity() };
		while (poses.size() < count)
		{
			poses.push_back(RandomMisalignment(gen, 0.1, 1.0));
		}
		return poses;
	}

private Q_SLOTS:

	void invalidInput()
	{
		CCCoreLib::PointCloud cloud;
		cloud.reserve(1);
		cloud.addPoint(CCVector3(0, 0, 0));

		Parameters params;
		params.voxelSize = 1.0;
		Result result;
		std::string error;

		QVERIFY(!Register({ &cloud }, params, result, error));

		CCCoreLib::PointCloud empty;
		QVERIFY(!Register({ &cloud, &empty }, params, result, error));

		params.referenceIndex = 2;
		QVERIFY(!Register({ &cloud, &cloud }, params, result, error));

		params.referenceIndex = 0;
		params.voxelSize = 0.0;
		QVERIFY(!Register({ &cloud, &cloud }, params, result, error));
	}

	void pointToPlane()
	{
		double maxInitialError = 0.0;
		double maxFinalError = 0.0;
		registerCourtyard(true, maxInitialError, maxFinalError);
		QVERIFY2(maxFinalError < 0.002, qPrintable(QString("max error %1 mm").arg(maxFinalError * 1000)));
	}

	//! Without normals (the point-to-point metric is much less accurate with partial overlaps)
	void pointToPoint()
	{
		double maxInitialError = 0.0;
		double maxFinalError = 0.0;
		registerCourtyard(false, maxInitialError, maxFinalError);
		QVERIFY2(maxFinalError < maxInitialError / 2, qPrintable(QString("max error %1 mm").arg(maxFinalError * 1000)));
	}

	//! A wrong pairwise registration in a loop must be rejected
	void inconsistentPair()
	{
		std::mt19937 gen(4);
		const std::vector<Eigen::Isometry3d> truth = SyntheticPoses(6, gen);

		Result result;
		for (unsigned s = 0; s < 6; ++s)
		{
			result.pairs.push_back(SyntheticPair(s, (s + 1) % 6, truth, gen));
			result.pairs.push_back(SyntheticPair(s, (s + 2) % 6, truth, gen));
		}

		//wrong registration: 20 cm off
		Eigen::Isometry3d offset = Eigen::Isometry3d::Identity();
		offset.translation() = Eigen::Vector3d(0.2, 0.0, 0.0);
		result.pairs[5].transformation = result.pairs[5].transformation * offset;

		//failed registration: ignored
		result.pairs.push_back(SyntheticPair(1, 4, truth, gen));
		result.pairs.back().registered = false;
		result.pairs.back().transformation = offset;

		QVERIFY(OptimizePoses(6, 0, 0.01, result));

		for (size_t k = 0; k < result.pairs.size(); ++k)
		{
			QCOMPARE(result.pairs[k].rejected, k == 5);
		}
		QVERIFY(result.pairs[5].residual > 0.1);

		for (unsigned s = 0; s < 6; ++s)
		{
			QVERIFY(result.linked[s]);
			const Eigen::Isometry3d diff = truth[s].inverse() * result.transformations[s];
			QVERIFY2(diff.translation().norm() < 0.001, qPrintable(QString("scan %1: %2 m").arg(s).arg(diff.translation().norm())));
		}
	}

	//! A wrong pairwise registration can't be detected if it's the only link of a scan
	void inconsistentBridge()
	{
		std::mt19937 gen(5);
		const std::vector<Eigen::Isometry3d> truth = SyntheticPoses(4, gen);

		Result result;
		result.pairs.push_back(SyntheticPair(0, 1, truth, gen));
		result.pairs.push_back(SyntheticPair(1, 2, truth, gen));
		result.pairs.push_back(SyntheticPair(2, 0, truth, gen));
		result.pairs.push_back(SyntheticPair(2, 3, truth, gen));

		Eigen::Isometry3d offset = Eigen::Isometry3d::Identity();
		offset.translation() = Eigen::Vector3d(0.2, 0.0, 0.0);
		result.pairs[3].transformation = result.pairs[3].transformation * offset;

		QVERIFY(OptimizePoses(4, 0, 0.01, result));
		for (const PairResult& pair : result.pairs)
		{
			QVERIFY(!pair.rejected);
		}
		QVERIFY(result.linked[3]);
		QVERIFY(result.pairs[3].residual < 1.0e-6);

		//invalid input
		result.pairs.push_back(SyntheticPair(3, 3, truth, gen));
		QVERIFY(!OptimizePoses(4, 0, 0.01, result));
		result.pairs.back().data = 4;
		QVERIFY(!OptimizePoses(4, 0, 0.01, result));
		result.pairs.pop_back();
		QVERIFY(!OptimizePoses(4, 4, 0.01, result));
	}

	//! A scan that doesn't overlap the others must not move
	void disconnectedScan()
	{
		std::mt19937 gen(3);
		const std::vector<Patch> scene = Scene();

		std::vector<SyntheticScan> scans;
		std::vector<CCCoreLib::GenericIndexedCloudPersist*> clouds;
		for (const Eigen::Vector3d& position : ScannerPositions(3))
		{
			const Eigen::Isometry3d misalignment = (scans.empty() ? Eigen::Isometry3d::Identity() : RandomMisalignment(gen, 0.05, 0.5));
			scans.push_back(MakeScan(scene, position, 15.0, 30.0, 0.002, misalignment, true, gen));
			clouds.push_back(scans.back().cloud.get());
		}

		//a scan far away
		Eigen::Isometry3d farAway = Eigen::Isometry3d::Identity();
		farAway.translation() = Eigen::Vector3d(100, 0, 0);
		scans.push_back(MakeScan(scene, Eigen::Vector3d(0, 0, 1.5), 15.0, 30.0, 0.002, farAway, true, gen));
		clouds.push_back(scans.back().cloud.get());

		Parameters params;
		params.voxelSize = 0.5;
		Result result;
		std::string error;
		QVERIFY2(Register(clouds, params, result, error), error.c_str());

		QVERIFY(result.linked[0] && result.linked[1] && result.linked[2]);
		QVERIFY(!result.linked[3]);
		QVERIFY(result.transformations[3].isApprox(Eigen::Isometry3d::Identity()));
		for (const PairResult& pair : result.pairs)
		{
			QVERIFY(pair.model != 3 && pair.data != 3);
		}
		for (size_t s = 0; s < 3; ++s)
		{
			QVERIFY(MaxError(scans[s], result.transformations[s]) < 0.003);
		}
	}
};

QTEST_GUILESS_MAIN(TestMultiScanRegistration)
#include "TestMultiScanRegistration.moc"
