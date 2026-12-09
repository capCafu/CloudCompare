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

#include "PoseGraph.h"

//Qt
#include <QTest>

//system
#include <random>

using namespace MultiScan;

namespace
{
	Vector6d RandomTwist(std::mt19937& gen, double maxTranslation, double maxAngle_rad)
	{
		std::uniform_real_distribution<double> unit(-1.0, 1.0);
		Eigen::Vector3d t(unit(gen), unit(gen), unit(gen));
		Eigen::Vector3d axis(unit(gen), unit(gen), unit(gen));
		axis.normalize();

		Vector6d xi;
		xi.head<3>() = maxTranslation * t;
		xi.tail<3>() = maxAngle_rad * std::abs(unit(gen)) * axis;
		return xi;
	}

	//! Returns the translation and rotation differences between two poses
	std::pair<double, double> Difference(const Eigen::Isometry3d& A, const Eigen::Isometry3d& B)
	{
		const Eigen::Isometry3d D = A.inverse() * B;
		return { D.translation().norm(), Eigen::AngleAxisd(Eigen::Matrix3d(D.linear())).angle() };
	}

	double Deg2Rad(double deg)
	{
		return deg * M_PI / 180;
	}
}

class TestPoseGraph : public QObject
{
	Q_OBJECT

private Q_SLOTS:

	void expLog()
	{
		std::mt19937 gen(1);
		for (double maxAngle : { 1.0e-9, 1.0e-4, 0.1, 1.0, 3.0 })
		{
			for (int k = 0; k < 100; ++k)
			{
				const Vector6d xi = RandomTwist(gen, 10.0, maxAngle);
				const Vector6d back = SE3::Log(SE3::Exp(xi));
				QVERIFY2((back - xi).norm() < 1.0e-9 * (1.0 + xi.norm()), qPrintable(QString("angle %1").arg(xi.tail<3>().norm())));
			}
		}

		//the translation of Exp is not the twist translation when there is a rotation
		Vector6d xi = Vector6d::Zero();
		xi(0) = 1.0;
		xi(5) = M_PI / 2;
		const Eigen::Isometry3d T = SE3::Exp(xi);
		QVERIFY((T.translation() - Eigen::Vector3d(2.0 / M_PI, 2.0 / M_PI, 0.0)).norm() < 1.0e-12);
	}

	void adjoint()
	{
		std::mt19937 gen(2);
		for (int k = 0; k < 100; ++k)
		{
			const Eigen::Isometry3d T = SE3::Exp(RandomTwist(gen, 100.0, 3.0));
			const Vector6d xi = RandomTwist(gen, 1.0, 1.0);

			const Eigen::Isometry3d lhs = T * SE3::Exp(xi) * T.inverse();
			const Eigen::Isometry3d rhs = SE3::Exp(SE3::Adjoint(T) * xi);
			QVERIFY(lhs.isApprox(rhs, 1.0e-9));
		}
	}

	void invalidGraphs()
	{
		PoseGraph graph;
		graph.addNode(Eigen::Isometry3d::Identity());
		graph.addNode(Eigen::Isometry3d::Identity());
		QVERIFY(graph.addEdge(0, 1, Eigen::Isometry3d::Identity(), Matrix6d::Identity()));
		QVERIFY(!graph.addEdge(0, 0, Eigen::Isometry3d::Identity(), Matrix6d::Identity()));
		QVERIFY(!graph.addEdge(0, 2, Eigen::Isometry3d::Identity(), Matrix6d::Identity()));

		//no fixed node
		QVERIFY(!graph.isConstrained());
		QVERIFY(!graph.optimize());

		//a free node without any link to a fixed node
		PoseGraph graph2;
		graph2.addNode(Eigen::Isometry3d::Identity(), true);
		graph2.addNode(Eigen::Isometry3d::Identity());
		graph2.addNode(Eigen::Isometry3d::Identity());
		graph2.addNode(Eigen::Isometry3d::Identity());
		graph2.addEdge(0, 1, Eigen::Isometry3d::Identity(), Matrix6d::Identity());
		graph2.addEdge(2, 3, Eigen::Isometry3d::Identity(), Matrix6d::Identity());
		QVERIFY(!graph2.isConstrained());
		QVERIFY(!graph2.optimize());
	}

	//! Exact measurements: the optimization must find the true poses
	void exactMeasurements()
	{
		std::mt19937 gen(3);
		const unsigned nodeCount = 8;

		std::vector<Eigen::Isometry3d> truth;
		for (unsigned n = 0; n < nodeCount; ++n)
		{
			truth.push_back(SE3::Exp(RandomTwist(gen, 20.0, Deg2Rad(90.0))));
		}

		PoseGraph graph;
		for (unsigned n = 0; n < nodeCount; ++n)
		{
			const Eigen::Isometry3d initial = (n == 0 ? truth[n] : truth[n] * SE3::Exp(RandomTwist(gen, 1.0, Deg2Rad(10.0))));
			graph.addNode(initial, n == 0);
		}
		for (unsigned i = 0; i < nodeCount; ++i)
		{
			for (unsigned j = i + 1; j < nodeCount; j += 2)
			{
				graph.addEdge(i, j, truth[i].inverse() * truth[j], Matrix6d::Identity());
			}
		}

		PoseGraph::Report report;
		QVERIFY(graph.optimize(100, &report));
		QVERIFY(report.converged);
		QVERIFY(report.finalCost < 1.0e-18);

		for (unsigned n = 0; n < nodeCount; ++n)
		{
			const auto diff = Difference(graph.pose(n), truth[n]);
			QVERIFY2(diff.first < 1.0e-9 && diff.second < 1.0e-9, qPrintable(QString("node %1: %2 m / %3 rad").arg(n).arg(diff.first).arg(diff.second)));
		}
	}

	//! A loop of scans with noisy measurements: the loop closure must reduce the drift
	void noisyLoop()
	{
		std::mt19937 gen(4);
		const unsigned nodeCount = 12;

		//scans around a building
		std::vector<Eigen::Isometry3d> truth;
		for (unsigned n = 0; n < nodeCount; ++n)
		{
			const double angle = 2 * M_PI * n / nodeCount;
			Eigen::Isometry3d T = Eigen::Isometry3d::Identity();
			T.linear() = Eigen::AngleAxisd(angle, Eigen::Vector3d::UnitZ()).toRotationMatrix();
			T.translation() = Eigen::Vector3d(30.0 * std::cos(angle), 30.0 * std::sin(angle), 0.0);
			truth.push_back(T);
		}

		//noisy measurements between consecutive scans (with the loop closure)
		std::vector<Eigen::Isometry3d> measurements;
		for (unsigned n = 0; n < nodeCount; ++n)
		{
			const unsigned next = (n + 1) % nodeCount;
			measurements.push_back(truth[n].inverse() * truth[next] * SE3::Exp(RandomTwist(gen, 0.02, Deg2Rad(0.2))));
		}

		//initial poses: chained measurements (without the loop closure)
		PoseGraph graph;
		Eigen::Isometry3d chained = truth[0];
		graph.addNode(chained, true);
		for (unsigned n = 1; n < nodeCount; ++n)
		{
			chained = chained * measurements[n - 1];
			graph.addNode(chained);
		}
		for (unsigned n = 0; n < nodeCount; ++n)
		{
			graph.addEdge(n, (n + 1) % nodeCount, measurements[n], Matrix6d::Identity());
		}

		double maxInitialError = 0.0;
		for (unsigned n = 0; n < nodeCount; ++n)
		{
			maxInitialError = std::max(maxInitialError, Difference(graph.pose(n), truth[n]).first);
		}

		PoseGraph::Report report;
		QVERIFY(graph.optimize(100, &report));
		QVERIFY(report.converged);
		QVERIFY(report.finalCost < report.initialCost);

		double maxFinalError = 0.0;
		for (unsigned n = 0; n < nodeCount; ++n)
		{
			maxFinalError = std::max(maxFinalError, Difference(graph.pose(n), truth[n]).first);
		}
		QVERIFY2(maxFinalError < maxInitialError / 2, qPrintable(QString("drift %1 m -> %2 m").arg(maxInitialError).arg(maxFinalError)));

		//it must be a minimum: small perturbations of the free poses can't decrease the cost
		const double optimum = graph.cost();
		for (int k = 0; k < 50; ++k)
		{
			PoseGraph perturbed;
			for (unsigned n = 0; n < nodeCount; ++n)
			{
				perturbed.addNode(n == 0 ? graph.pose(n) : graph.pose(n) * SE3::Exp(RandomTwist(gen, 1.0e-4, 1.0e-5)), n == 0);
			}
			for (unsigned e = 0; e < graph.edgeCount(); ++e)
			{
				perturbed.addEdge(graph.edge(e).i, graph.edge(e).j, graph.edge(e).measurement, graph.edge(e).information);
			}
			QVERIFY(perturbed.cost() >= optimum * (1.0 - 1.0e-9));
		}
	}

	//! Each measurement only constrains some directions (e.g. a wall), but all together constrain everything
	void partialInformation()
	{
		std::mt19937 gen(5);

		Eigen::Isometry3d truth = SE3::Exp(RandomTwist(gen, 2.0, Deg2Rad(5.0)));

		//information of a planar measurement: translation along the normal + rotations around the 2 in-plane axes
		auto PlaneInformation = [](const Eigen::Vector3d& normal)
		{
			Matrix6d information = Matrix6d::Zero();
			information.topLeftCorner<3, 3>() = normal * normal.transpose();
			information.bottomRightCorner<3, 3>() = Eigen::Matrix3d::Identity() - normal * normal.transpose();
			return information;
		};

		PoseGraph graph;
		graph.addNode(Eigen::Isometry3d::Identity(), true);
		graph.addNode(Eigen::Isometry3d::Identity());
		graph.addEdge(0, 1, truth, PlaneInformation(Eigen::Vector3d::UnitX()));
		graph.addEdge(0, 1, truth, PlaneInformation(Eigen::Vector3d::UnitY()));
		graph.addEdge(0, 1, truth, PlaneInformation(Eigen::Vector3d::UnitZ()));

		QVERIFY(graph.optimize());
		const auto diff = Difference(graph.pose(1), truth);
		QVERIFY2(diff.first < 1.0e-8 && diff.second < 1.0e-8, qPrintable(QString("%1 m / %2 rad").arg(diff.first).arg(diff.second)));
	}
};

QTEST_GUILESS_MAIN(TestPoseGraph)
#include "TestPoseGraph.moc"
