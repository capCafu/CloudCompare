#pragma once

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

//Eigen
#include <Eigen/Core>
#include <Eigen/Geometry>

//system
#include <vector>

namespace MultiScan
{
	using Vector6d = Eigen::Matrix<double, 6, 1>;
	using Matrix6d = Eigen::Matrix<double, 6, 6>;

	//! SE(3) helpers
	/** The tangent vectors are ordered as (translation part, rotation part).
	**/
	namespace SE3
	{
		//! Exponential map
		Eigen::Isometry3d Exp(const Vector6d& xi);
		//! Logarithm map
		Vector6d Log(const Eigen::Isometry3d& T);
		//! Adjoint matrix (T * Exp(xi) * T^-1 = Exp(Adjoint(T) * xi))
		Matrix6d Adjoint(const Eigen::Isometry3d& T);
	}

	//! Pose graph optimization
	/** Each node is a pose X (from the local frame of a scan to the world frame).
		Each edge (i, j) is a measurement T_ij of the relative pose X_i^-1 * X_j
		(i.e. the transformation that registers the scan j on the scan i), with its
		information matrix.

		The optimization minimizes the sum of e_ij^T * Omega_ij * e_ij, with
		e_ij = Log(T_ij^-1 * X_i^-1 * X_j), with the Levenberg-Marquardt algorithm.
		At least one node must be fixed, and each free node must be connected to a
		fixed node.
	**/
	class PoseGraph
	{
	public:
		struct Edge
		{
			unsigned i = 0;
			unsigned j = 0;
			//! Measured relative pose T_ij
			Eigen::Isometry3d measurement = Eigen::Isometry3d::Identity();
			//! Information matrix (inverse covariance)
			/** For a perturbation of the measurement on the right side: T_ij * Exp(eta)
				(i.e. expressed in the frame of the node j).
			**/
			Matrix6d information = Matrix6d::Identity();
		};

		struct Report
		{
			unsigned iterations = 0;
			double initialCost = 0.0;
			double finalCost = 0.0;
			bool converged = false;
		};

		//! Adds a node and returns its index
		unsigned addNode(const Eigen::Isometry3d& pose, bool fixed = false);

		//! Adds an edge (returns false if the node indexes are invalid)
		bool addEdge(unsigned i, unsigned j, const Eigen::Isometry3d& T_ij, const Matrix6d& information);

		unsigned nodeCount() const { return static_cast<unsigned>(m_poses.size()); }
		unsigned edgeCount() const { return static_cast<unsigned>(m_edges.size()); }

		const Eigen::Isometry3d& pose(unsigned i) const { return m_poses[i]; }
		const Edge& edge(unsigned index) const { return m_edges[index]; }
		bool isFixed(unsigned i) const { return m_fixed[i]; }

		//! Returns the error of an edge with the current poses
		Vector6d edgeError(unsigned index) const;

		//! Returns the total cost with the current poses
		double cost() const;

		//! Returns whether each free node is connected to a fixed node
		bool isConstrained() const;

		//! Optimizes the poses
		/** \return false if the problem is ill-posed (no fixed node, free node not
			connected to a fixed node, singular system) or not enough memory
		**/
		bool optimize(unsigned maxIterations = 100, Report* report = nullptr);

	protected:
		std::vector<Eigen::Isometry3d> m_poses;
		std::vector<bool> m_fixed;
		std::vector<Edge> m_edges;
	};
}
