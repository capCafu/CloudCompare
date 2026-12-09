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

//Eigen
#include <Eigen/SparseCholesky>

//system
#include <algorithm>
#include <cmath>
#include <limits>
#include <new>

using namespace MultiScan;

namespace
{
	Eigen::Matrix3d Hat(const Eigen::Vector3d& v)
	{
		Eigen::Matrix3d M;
		M <<    0.0, -v.z(),  v.y(),
		      v.z(),    0.0, -v.x(),
		     -v.y(),  v.x(),    0.0;
		return M;
	}

	//! First order approximation of the inverse of the right Jacobian of SE(3): I + ad(xi) / 2
	Matrix6d InverseRightJacobian(const Vector6d& xi)
	{
		const Eigen::Matrix3d rhoHat = Hat(xi.head<3>()) / 2;
		const Eigen::Matrix3d phiHat = Hat(xi.tail<3>()) / 2;

		Matrix6d J = Matrix6d::Identity();
		J.topLeftCorner<3, 3>() += phiHat;
		J.topRightCorner<3, 3>() += rhoHat;
		J.bottomRightCorner<3, 3>() += phiHat;
		return J;
	}

	void Orthonormalize(Eigen::Isometry3d& T)
	{
		T.linear() = Eigen::Quaterniond(T.linear()).normalized().toRotationMatrix();
	}
}

Eigen::Isometry3d SE3::Exp(const Vector6d& xi)
{
	const Eigen::Vector3d rho = xi.head<3>();
	const Eigen::Vector3d phi = xi.tail<3>();
	const double theta = phi.norm();
	const Eigen::Matrix3d Phi = Hat(phi);

	//V = I + (1 - cos(theta)) / theta^2 * Phi + (theta - sin(theta)) / theta^3 * Phi^2
	double a = 0.0;
	double b = 0.0;
	if (theta < 1.0e-3)
	{
		const double theta2 = theta * theta;
		a = 0.5 - theta2 / 24;
		b = 1.0 / 6 - theta2 / 120;
	}
	else
	{
		const double theta2 = theta * theta;
		a = (1.0 - std::cos(theta)) / theta2;
		b = (theta - std::sin(theta)) / (theta2 * theta);
	}
	const Eigen::Matrix3d V = Eigen::Matrix3d::Identity() + a * Phi + b * Phi * Phi;

	Eigen::Isometry3d T = Eigen::Isometry3d::Identity();
	if (theta > 0.0)
	{
		T.linear() = Eigen::AngleAxisd(theta, phi / theta).toRotationMatrix();
	}
	T.translation() = V * rho;
	return T;
}

Vector6d SE3::Log(const Eigen::Isometry3d& T)
{
	const Eigen::AngleAxisd aa(Eigen::Matrix3d(T.linear()));
	const double theta = aa.angle();
	const Eigen::Vector3d phi = theta * aa.axis();
	const Eigen::Matrix3d Phi = Hat(phi);

	//V^-1 = I - Phi / 2 + (1 - theta / 2 * cot(theta / 2)) / theta^2 * Phi^2
	double c = 0.0;
	if (theta < 1.0e-3)
	{
		c = 1.0 / 12 + theta * theta / 720;
	}
	else
	{
		c = (1.0 - theta * std::sin(theta) / (2 * (1.0 - std::cos(theta)))) / (theta * theta);
	}
	const Eigen::Matrix3d Vinv = Eigen::Matrix3d::Identity() - Phi / 2 + c * Phi * Phi;

	Vector6d xi;
	xi.head<3>() = Vinv * T.translation();
	xi.tail<3>() = phi;
	return xi;
}

Matrix6d SE3::Adjoint(const Eigen::Isometry3d& T)
{
	const Eigen::Matrix3d R = T.linear();

	Matrix6d A = Matrix6d::Zero();
	A.topLeftCorner<3, 3>() = R;
	A.topRightCorner<3, 3>() = Hat(T.translation()) * R;
	A.bottomRightCorner<3, 3>() = R;
	return A;
}

unsigned PoseGraph::addNode(const Eigen::Isometry3d& pose, bool fixed/*=false*/)
{
	m_poses.push_back(pose);
	m_fixed.push_back(fixed);
	return static_cast<unsigned>(m_poses.size() - 1);
}

bool PoseGraph::addEdge(unsigned i, unsigned j, const Eigen::Isometry3d& T_ij, const Matrix6d& information)
{
	if (i == j || i >= m_poses.size() || j >= m_poses.size())
	{
		return false;
	}

	Edge edge;
	edge.i = i;
	edge.j = j;
	edge.measurement = T_ij;
	edge.information = (information + information.transpose()) / 2;
	m_edges.push_back(edge);

	return true;
}

Vector6d PoseGraph::edgeError(unsigned index) const
{
	const Edge& edge = m_edges[index];
	return SE3::Log(edge.measurement.inverse() * m_poses[edge.i].inverse() * m_poses[edge.j]);
}

double PoseGraph::cost() const
{
	double sum = 0.0;
	for (unsigned k = 0; k < m_edges.size(); ++k)
	{
		const Vector6d e = edgeError(k);
		sum += e.dot(m_edges[k].information * e);
	}
	return sum;
}

bool PoseGraph::isConstrained() const
{
	const size_t nodeCount = m_poses.size();

	std::vector<std::vector<unsigned>> neighbours(nodeCount);
	for (const Edge& edge : m_edges)
	{
		neighbours[edge.i].push_back(edge.j);
		neighbours[edge.j].push_back(edge.i);
	}

	//flood fill from the fixed nodes
	std::vector<bool> reached(m_fixed);
	std::vector<unsigned> stack;
	for (unsigned n = 0; n < nodeCount; ++n)
	{
		if (m_fixed[n])
		{
			stack.push_back(n);
		}
	}
	if (stack.empty())
	{
		return false;
	}

	while (!stack.empty())
	{
		const unsigned n = stack.back();
		stack.pop_back();
		for (unsigned m : neighbours[n])
		{
			if (!reached[m])
			{
				reached[m] = true;
				stack.push_back(m);
			}
		}
	}

	return std::all_of(reached.begin(), reached.end(), [](bool r) { return r; });
}

bool PoseGraph::optimize(unsigned maxIterations/*=100*/, Report* report/*=nullptr*/)
{
	Report localReport;
	Report& rep = report ? *report : localReport;
	rep = Report();

	if (!isConstrained())
	{
		return false;
	}

	rep.initialCost = rep.finalCost = cost();

	try
	{
		//index of the first unknown of each free node
		std::vector<int> firstUnknown(m_poses.size(), -1);
		int unknownCount = 0;
		for (size_t n = 0; n < m_poses.size(); ++n)
		{
			if (!m_fixed[n])
			{
				firstUnknown[n] = unknownCount;
				unknownCount += 6;
			}
		}
		if (unknownCount == 0)
		{
			rep.converged = true;
			return true;
		}

		using SparseMatrix = Eigen::SparseMatrix<double>;
		std::vector<Eigen::Triplet<double>> triplets;
		triplets.reserve(m_edges.size() * 4 * 36 + unknownCount);

		double currentCost = rep.initialCost;
		rep.converged = (currentCost == 0.0);
		double lambda = 1.0e-4;
		static const double c_maxLambda = 1.0e12;

		for (unsigned iteration = 0; iteration < maxIterations && !rep.converged; ++iteration)
		{
			rep.iterations = iteration + 1;

			//normal equations
			triplets.clear();
			for (int k = 0; k < unknownCount; ++k)
			{
				triplets.emplace_back(k, k, 0.0); //the diagonal must be in the pattern
			}
			Eigen::VectorXd b = Eigen::VectorXd::Zero(unknownCount);

			for (unsigned k = 0; k < m_edges.size(); ++k)
			{
				const Edge& edge = m_edges[k];
				const Vector6d e = edgeError(k);
				const Matrix6d Jinv = InverseRightJacobian(e);
				const Matrix6d Ji = -Jinv * SE3::Adjoint(m_poses[edge.j].inverse() * m_poses[edge.i]);
				const Matrix6d& Jj = Jinv;

				const int unknowns[2] = { firstUnknown[edge.i], firstUnknown[edge.j] };
				const Matrix6d* jacobians[2] = { &Ji, &Jj };

				for (int r = 0; r < 2; ++r)
				{
					if (unknowns[r] < 0)
						continue;

					const Matrix6d JtOmega = jacobians[r]->transpose() * edge.information;
					b.segment<6>(unknowns[r]) += JtOmega * e;

					for (int c = 0; c < 2; ++c)
					{
						if (unknowns[c] < 0)
							continue;

						const Matrix6d block = JtOmega * *jacobians[c];
						for (int u = 0; u < 6; ++u)
						{
							for (int v = 0; v < 6; ++v)
							{
								triplets.emplace_back(unknowns[r] + u, unknowns[c] + v, block(u, v));
							}
						}
					}
				}
			}

			SparseMatrix H(unknownCount, unknownCount);
			H.setFromTriplets(triplets.begin(), triplets.end());

			double maxDiagonal = 0.0;
			for (int k = 0; k < unknownCount; ++k)
			{
				maxDiagonal = std::max(maxDiagonal, H.coeff(k, k));
			}
			const double minDiagonal = std::max(maxDiagonal * 1.0e-9, std::numeric_limits<double>::min());

			//Levenberg-Marquardt step
			bool improved = false;
			while (!improved)
			{
				SparseMatrix damped = H;
				for (int k = 0; k < unknownCount; ++k)
				{
					damped.coeffRef(k, k) += lambda * std::max(H.coeff(k, k), minDiagonal);
				}

				Eigen::SimplicialLDLT<SparseMatrix> solver(damped);
				Eigen::VectorXd delta;
				if (solver.info() == Eigen::Success)
				{
					delta = solver.solve(-b);
				}

				if (solver.info() == Eigen::Success && delta.allFinite())
				{
					std::vector<Eigen::Isometry3d> previousPoses = m_poses;
					for (size_t n = 0; n < m_poses.size(); ++n)
					{
						if (firstUnknown[n] >= 0)
						{
							m_poses[n] = m_poses[n] * SE3::Exp(delta.segment<6>(firstUnknown[n]));
							Orthonormalize(m_poses[n]);
						}
					}

					//only the steps that decrease the cost are accepted (otherwise the poses could drift
					//along the directions that are not constrained)
					const double newCost = cost();
					if (newCost < currentCost)
					{
						improved = true;
						lambda = std::max(lambda / 10, 1.0e-12);
						if (currentCost - newCost <= 1.0e-10 * currentCost || delta.lpNorm<Eigen::Infinity>() < 1.0e-12)
						{
							rep.converged = true;
						}
						currentCost = newCost;
						continue;
					}

					m_poses.swap(previousPoses);
				}

				lambda *= 10;
				if (lambda > c_maxLambda)
				{
					//no step can decrease the cost anymore
					rep.converged = true;
					break;
				}
			}
		}

		rep.finalCost = currentCost;
	}
	catch (const std::bad_alloc&)
	{
		return false;
	}

	return true;
}
