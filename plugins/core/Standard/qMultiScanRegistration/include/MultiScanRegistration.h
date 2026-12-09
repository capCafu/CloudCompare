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

#include "PoseGraph.h"

//CCCoreLib
#include <RegistrationTools.h>

//system
#include <string>
#include <vector>

namespace CCCoreLib
{
	class GenericIndexedCloudPersist;
	class GenericProgressCallback;
}

namespace MultiScan
{
	//! Multi-scan registration parameters
	struct Parameters
	{
		//! Size of the voxels used to find the overlapping scans
		/** The scans must be roughly aligned already, with a misalignment
			smaller than this size.
		**/
		double voxelSize = 0.0;

		//! Minimum overlap ratio of a pair of scans (ratio of the points of one of the scans in the overlap)
		double minOverlap = 0.1;

		//! Index of the reference scan (that doesn't move)
		unsigned referenceIndex = 0;

		//! ICP: min RMS decrease between two iterations to continue
		double minRMSDecrease = 1.0e-5;
		//! ICP: max number of points per cloud
		unsigned samplingLimit = 50000;
		//! ICP: whether to use the point-to-plane metric (when the model scan has normals)
		bool pointToPlane = true;
		//! ICP: robust weighting of the couples
		CCCoreLib::ICPRegistrationTools::ROBUST_WEIGHTING robustWeighting = CCCoreLib::ICPRegistrationTools::CAUCHY_WEIGHTING;
		//! ICP: max number of threads (0 = all)
		int maxThreadCount = 0;

		//! Number of couples used to estimate the uncertainty of each pairwise registration
		unsigned informationSampleCount = 20000;

		//! Max residual of a pair after the global optimization, before it's rejected (0 = voxel size / 10)
		/** The residual is the RMS displacement of the overlapping points between
			the pairwise registration and the global one.
		**/
		double maxResidual = 0.0;
	};

	//! Pairwise registration result
	struct PairResult
	{
		unsigned model = 0;			//!< index of the model scan
		unsigned data = 0;			//!< index of the data scan (registered on the model scan)
		double overlap = 0.0;		//!< estimated ratio of the points of the data scan in the overlap
		bool registered = false;	//!< whether the pairwise registration succeeded
		std::string error;			//!< error message (if the pairwise registration failed)
		double rms = 0.0;			//!< final ICP RMS
		unsigned couples = 0;		//!< number of couples used to estimate the uncertainty
		bool rejected = false;		//!< whether the pair was rejected as inconsistent with the others
		double residual = 0.0;		//!< RMS displacement of the overlapping points between the pairwise and global registrations

		Eigen::Isometry3d transformation = Eigen::Isometry3d::Identity();	//!< pairwise registration (in the centered frame)
		Matrix6d information = Matrix6d::Zero();							//!< information matrix of the pairwise registration
		Matrix6d displacement = Matrix6d::Zero();							//!< mean squared displacement of the overlapping points (quadratic form)
	};

	//! Multi-scan registration result
	struct Result
	{
		//! Transformation to apply to the points of each scan
		std::vector<Eigen::Isometry3d> transformations;
		//! Whether each scan is linked to the reference scan (otherwise, it doesn't move)
		std::vector<bool> linked;
		//! Pairs of overlapping scans
		std::vector<PairResult> pairs;
		//! Global optimization report
		PoseGraph::Report optimization;
		//! Center of the scans (the pairwise transformations are expressed relatively to this point)
		Eigen::Vector3d center = Eigen::Vector3d::Zero();
		//! Max residual used to reject the inconsistent pairs
		double maxResidual = 0.0;
	};

	//! Registers several scans at once
	/** 1. finds the overlapping pairs of scans (voxel grid)
		2. registers each pair (ICP) and estimates the uncertainty of the result
		3. optimizes all the poses at once (pose graph), and rejects the pairs that are
		   inconsistent with the others
		\return false in case of error (invalid input, not enough memory, canceled)
	**/
	bool Register(	const std::vector<CCCoreLib::GenericIndexedCloudPersist*>& scans,
					const Parameters& params,
					Result& result,
					std::string& errorMessage,
					CCCoreLib::GenericProgressCallback* progressCb = nullptr);

	//! Optimizes the poses of the scans from the pairwise registrations (step 3 of Register)
	/** The optimization starts from the chained pairwise registrations (the pairs with the
		largest overlaps first). It's robust to the wrong pairwise registrations (Geman-McClure
		weights with graduated non-convexity). Then the pairs with a residual above maxResidual
		are rejected (as long as the scans stay linked), and the poses are optimized again.
		Uses result.pairs and result.center, and updates the other fields.
		\return false if the optimization failed (invalid input or not enough memory)
	**/
	bool OptimizePoses(unsigned scanCount, unsigned referenceIndex, double maxResidual, Result& result);
}
