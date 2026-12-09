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
#include <DgmOctree.h>
#include <GenericIndexedCloudPersist.h>
#include <GenericProgressCallback.h>
#include <ReferenceCloud.h>

//system
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <new>

using namespace MultiScan;
using CCCoreLib::GenericIndexedCloudPersist;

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

	Eigen::Isometry3d Translation(const Eigen::Vector3d& t)
	{
		Eigen::Isometry3d T = Eigen::Isometry3d::Identity();
		T.translation() = t;
		return T;
	}

	Eigen::Vector3d ToEigen(const CCVector3& P)
	{
		return { static_cast<double>(P.x), static_cast<double>(P.y), static_cast<double>(P.z) };
	}

	//! Number of voxels along each dimension (21 bits per dimension in a 64 bits key)
	constexpr int64_t c_maxVoxelIndex = (int64_t(1) << 21) - 1;

	//! Voxels occupied by a scan
	struct Voxels
	{
		std::vector<uint64_t> keys;		//!< sorted keys
		std::vector<unsigned> counts;	//!< number of points in each voxel
		unsigned pointCount = 0;
	};

	using VoxelIndex = Eigen::Matrix<int64_t, 3, 1>;

	VoxelIndex ComputeVoxelIndex(const CCVector3& P, const Eigen::Vector3d& origin, double voxelSize)
	{
		const Eigen::Vector3d Q = (ToEigen(P) - origin) / voxelSize;
		VoxelIndex index;
		for (int d = 0; d < 3; ++d)
		{
			index[d] = std::clamp(static_cast<int64_t>(std::floor(Q[d])), int64_t(0), c_maxVoxelIndex);
		}
		return index;
	}

	uint64_t VoxelKey(const VoxelIndex& index)
	{
		return (static_cast<uint64_t>(index.x()) << 42) | (static_cast<uint64_t>(index.y()) << 21) | static_cast<uint64_t>(index.z());
	}

	void ComputeVoxels(GenericIndexedCloudPersist& cloud, const Eigen::Vector3d& origin, double voxelSize, Voxels& voxels)
	{
		voxels.pointCount = cloud.size();

		std::vector<uint64_t> pointKeys(voxels.pointCount);
		for (unsigned i = 0; i < voxels.pointCount; ++i)
		{
			pointKeys[i] = VoxelKey(ComputeVoxelIndex(*cloud.getPoint(i), origin, voxelSize));
		}
		std::sort(pointKeys.begin(), pointKeys.end());

		voxels.keys.clear();
		voxels.counts.clear();
		for (uint64_t key : pointKeys)
		{
			if (voxels.keys.empty() || voxels.keys.back() != key)
			{
				voxels.keys.push_back(key);
				voxels.counts.push_back(1);
			}
			else
			{
				++voxels.counts.back();
			}
		}
		voxels.keys.shrink_to_fit();
		voxels.counts.shrink_to_fit();
	}

	//! Computes the ratio of the points of A in the voxels of B, and the ratio of the points of B in the voxels of A
	void OverlapRatios(const Voxels& A, const Voxels& B, double& aInB, double& bInA)
	{
		size_t aCount = 0;
		size_t bCount = 0;
		size_t a = 0;
		size_t b = 0;
		while (a < A.keys.size() && b < B.keys.size())
		{
			if (A.keys[a] < B.keys[b])
			{
				++a;
			}
			else if (B.keys[b] < A.keys[a])
			{
				++b;
			}
			else
			{
				aCount += A.counts[a++];
				bCount += B.counts[b++];
			}
		}

		aInB = static_cast<double>(aCount) / A.pointCount;
		bInA = static_cast<double>(bCount) / B.pointCount;
	}

	//! Extracts the points of a scan that are close to the voxels of another scan (in the same voxel or a neighbouring one)
	/** At most maxCheckedCount points are checked (regularly sampled).
	**/
	std::unique_ptr<CCCoreLib::ReferenceCloud> CropToOverlap(	GenericIndexedCloudPersist* cloud,
																const Voxels& otherVoxels,
																const Eigen::Vector3d& origin,
																double voxelSize,
																unsigned maxCheckedCount)
	{
		auto IsOccupied = [&](const VoxelIndex& index)
		{
			return std::binary_search(otherVoxels.keys.begin(), otherVoxels.keys.end(), VoxelKey(index));
		};

		auto subset = std::make_unique<CCCoreLib::ReferenceCloud>(cloud);

		const unsigned pointCount = cloud->size();
		const unsigned step = std::max(1u, pointCount / std::max(1u, maxCheckedCount));
		for (unsigned i = 0; i < pointCount; i += step)
		{
			const VoxelIndex index = ComputeVoxelIndex(*cloud->getPoint(i), origin, voxelSize);

			bool inOverlap = IsOccupied(index);
			for (int64_t dx = -1; dx <= 1 && !inOverlap; ++dx)
			{
				for (int64_t dy = -1; dy <= 1 && !inOverlap; ++dy)
				{
					for (int64_t dz = -1; dz <= 1 && !inOverlap; ++dz)
					{
						const VoxelIndex neighbour = index + VoxelIndex(dx, dy, dz);
						if (neighbour.minCoeff() >= 0 && neighbour.maxCoeff() <= c_maxVoxelIndex)
						{
							inOverlap = IsOccupied(neighbour);
						}
					}
				}
			}

			if (inOverlap && !subset->addPointIndex(i))
			{
				throw std::bad_alloc();
			}
		}

		return subset;
	}

	//! Nearest neighbour search (within a max distance)
	class NearestNeighbourSearch
	{
	public:
		explicit NearestNeighbourSearch(GenericIndexedCloudPersist* cloud)
			: m_octree(cloud)
		{}

		bool build(double maxDistance)
		{
			if (m_octree.build() <= 0)
			{
				return false;
			}
			m_search.level = m_octree.findBestLevelForAGivenNeighbourhoodSizeExtraction(static_cast<PointCoordinateType>(maxDistance));
			m_search.maxSearchSquareDistd = maxDistance * maxDistance;
			return true;
		}

		//! Returns false if no point was found within the max distance (throws std::bad_alloc if not enough memory)
		bool find(const CCVector3& P, unsigned& index)
		{
			bool inBounds = false;
			m_octree.getTheCellPosWhichIncludesThePoint(&P, m_search.cellPos, m_search.level, inBounds);
			if (!inBounds)
			{
				return false;
			}
			m_octree.computeCellCenter(m_search.cellPos, m_search.level, m_search.cellCenter);
			m_search.queryPoint = P;
			m_search.alreadyVisitedNeighbourhoodSize = 0;
			m_search.minimalCellsSetToVisit.clear();

			const double squareDistance = m_octree.findTheNearestNeighborStartingFromCell(m_search);
			if (std::isnan(squareDistance))
			{
				throw std::bad_alloc();
			}
			if (squareDistance < 0)
			{
				return false;
			}

			index = m_search.theNearestPointIndex;
			return true;
		}

	private:
		CCCoreLib::DgmOctree m_octree;
		CCCoreLib::DgmOctree::NearestNeighboursSearchStruct m_search;
	};

	//! Scans linked to the reference scan by the active pairs
	std::vector<bool> LinkedScans(size_t scanCount, unsigned referenceIndex, const std::vector<PairResult>& pairs, const std::vector<bool>& active)
	{
		std::vector<bool> linked(scanCount, false);
		linked[referenceIndex] = true;

		bool changed = true;
		while (changed)
		{
			changed = false;
			for (size_t k = 0; k < pairs.size(); ++k)
			{
				if (active[k] && linked[pairs[k].model] != linked[pairs[k].data])
				{
					linked[pairs[k].model] = linked[pairs[k].data] = true;
					changed = true;
				}
			}
		}

		return linked;
	}

	//! Poses obtained by chaining the pairwise registrations along the maximum overlap spanning tree
	std::vector<Eigen::Isometry3d> SpanningTreePoses(unsigned scanCount, unsigned referenceIndex, const std::vector<PairResult>& pairs, const std::vector<bool>& active)
	{
		std::vector<Eigen::Isometry3d> poses(scanCount, Eigen::Isometry3d::Identity());
		std::vector<bool> inTree(scanCount, false);
		inTree[referenceIndex] = true;

		while (true)
		{
			size_t best = pairs.size();
			for (size_t k = 0; k < pairs.size(); ++k)
			{
				if (active[k] && inTree[pairs[k].model] != inTree[pairs[k].data] && (best == pairs.size() || pairs[k].overlap > pairs[best].overlap))
				{
					best = k;
				}
			}
			if (best == pairs.size())
			{
				break;
			}

			//X_model^-1 * X_data = T
			const PairResult& pair = pairs[best];
			if (inTree[pair.model])
			{
				poses[pair.data] = poses[pair.model] * pair.transformation;
				inTree[pair.data] = true;
			}
			else
			{
				poses[pair.model] = poses[pair.data] * pair.transformation.inverse();
				inTree[pair.model] = true;
			}
		}

		return poses;
	}

	//! Updates the residual of each pair: RMS displacement of the overlapping points between the pairwise and global registrations
	void UpdateResiduals(std::vector<PairResult>& pairs, const std::vector<Eigen::Isometry3d>& poses)
	{
		for (PairResult& pair : pairs)
		{
			if (pair.registered)
			{
				const Vector6d e = SE3::Log(pair.transformation.inverse() * poses[pair.model].inverse() * poses[pair.data]);
				pair.residual = std::sqrt(std::max(0.0, e.dot(pair.displacement * e)));
			}
		}
	}

	//! Optimizes the poses with the active pairs (weighted)
	bool Optimize(	unsigned scanCount,
					unsigned referenceIndex,
					const std::vector<bool>& linked,
					const std::vector<PairResult>& pairs,
					const std::vector<bool>& active,
					const std::vector<double>& weights,
					std::vector<Eigen::Isometry3d>& poses,
					PoseGraph::Report& report)
	{
		PoseGraph graph;
		for (unsigned s = 0; s < scanCount; ++s)
		{
			//the scans that are not linked to the reference don't move
			graph.addNode(poses[s], s == referenceIndex || !linked[s]);
		}
		for (size_t k = 0; k < pairs.size(); ++k)
		{
			if (active[k] && weights[k] > 0)
			{
				graph.addEdge(pairs[k].model, pairs[k].data, pairs[k].transformation, weights[k] * pairs[k].information);
			}
		}

		if (!graph.optimize(100, &report))
		{
			return false;
		}

		for (unsigned s = 0; s < scanCount; ++s)
		{
			poses[s] = graph.pose(s);
		}
		return true;
	}

	//! Progress notification
	class Progress
	{
	public:
		explicit Progress(CCCoreLib::GenericProgressCallback* callback)
			: m_callback(callback)
		{
			if (m_callback)
			{
				m_callback->setMethodTitle("Multi-scan registration");
				m_callback->start();
			}
		}

		~Progress()
		{
			if (m_callback)
			{
				m_callback->stop();
			}
		}

		//! Returns false if the process has been canceled
		bool update(const std::string& info, float percent)
		{
			if (!m_callback)
			{
				return true;
			}
			if (m_callback->textCanBeEdited())
			{
				m_callback->setInfo(info.c_str());
			}
			m_callback->update(percent);
			return !m_callback->isCancelRequested();
		}

	private:
		CCCoreLib::GenericProgressCallback* m_callback;
	};

	//! Pairwise registration of the scan 'data' on the scan 'model' (ICP)
	void RegisterPair(	GenericIndexedCloudPersist* model,
						const Voxels& modelVoxels,
						GenericIndexedCloudPersist* data,
						const Voxels& dataVoxels,
						const Eigen::Vector3d& origin,
						const Eigen::Vector3d& center,
						const Parameters& params,
						PairResult& pair)
	{
		using CCCoreLib::ICPRegistrationTools;

		//only the overlapping parts are registered
		const unsigned maxCheckedCount = std::max(params.samplingLimit, 1000u) * 10;
		std::unique_ptr<CCCoreLib::ReferenceCloud> modelOverlap = CropToOverlap(model, dataVoxels, origin, params.voxelSize, maxCheckedCount);
		std::unique_ptr<CCCoreLib::ReferenceCloud> dataOverlap = CropToOverlap(data, modelVoxels, origin, params.voxelSize, maxCheckedCount);
		if (modelOverlap->size() < 10 || dataOverlap->size() < 10)
		{
			pair.error = "Not enough points in the overlap";
			return;
		}

		ICPRegistrationTools::Parameters icp;
		icp.convType = ICPRegistrationTools::MAX_ERROR_CONVERGENCE;
		icp.minRMSDecrease = params.minRMSDecrease;
		icp.samplingLimit = params.samplingLimit;
		icp.errorMetric = (params.pointToPlane && model->normalsAvailable() ? ICPRegistrationTools::POINT_TO_PLANE : ICPRegistrationTools::POINT_TO_POINT);
		icp.robustWeighting = params.robustWeighting;
		//the clouds are cropped to the overlap: with the point-to-plane metric, the robust weighting handles the
		//remaining outliers. Otherwise, the farthest couples are ignored (with the point-to-point metric, the
		//couples at the borders of the overlap are biased)
		const bool robustPointToPlane = (icp.errorMetric == ICPRegistrationTools::POINT_TO_PLANE && icp.robustWeighting != ICPRegistrationTools::NO_ROBUST_WEIGHTING);
		icp.finalOverlapRatio = (robustPointToPlane ? 1.0 : 0.9);
		icp.maxThreadCount = params.maxThreadCount;

		ICPRegistrationTools::ScaledTransformation transformation;
		unsigned pointCount = 0;
		const ICPRegistrationTools::RESULT_TYPE result = ICPRegistrationTools::Register(modelOverlap.get(), nullptr, dataOverlap.get(), icp, transformation, pair.rms, pointCount);

		switch (result)
		{
		case ICPRegistrationTools::ICP_NOTHING_TO_DO:
		case ICPRegistrationTools::ICP_APPLY_TRANSFO:
			break;
		case ICPRegistrationTools::ICP_ERROR_NOT_ENOUGH_MEMORY:
			throw std::bad_alloc();
		default:
			pair.error = "ICP failed (error " + std::to_string(result) + ")";
			return;
		}

		Eigen::Isometry3d T = Eigen::Isometry3d::Identity();
		if (transformation.R.isValid())
		{
			for (unsigned r = 0; r < 3; ++r)
			{
				for (unsigned c = 0; c < 3; ++c)
				{
					T.linear()(r, c) = transformation.R.getValue(r, c);
				}
			}
		}
		T.translation() = Eigen::Vector3d(transformation.T.x, transformation.T.y, transformation.T.z);

		//in the centered frame
		pair.transformation = Translation(-center) * T * Translation(center);
		pair.registered = true;
	}

	//! Ratio of the point-to-point information added to the point-to-plane information
	constexpr double c_pointToPointRatio = 0.01;

	//! Estimates the information matrix of a pairwise registration
	/** With the couples between the registered data scan and the model scan (Hessian of the
		point-to-plane or point-to-point error, divided by the squared ICP RMS).
	**/
	void EstimateInformation(	GenericIndexedCloudPersist* model,
								NearestNeighbourSearch& modelSearch,
								GenericIndexedCloudPersist* data,
								const Eigen::Vector3d& center,
								const Parameters& params,
								PairResult& pair)
	{
		const bool pointToPlane = (params.pointToPlane && model->normalsAvailable());

		const Eigen::Isometry3d T = Translation(center) * pair.transformation * Translation(-center);
		const Eigen::Matrix3d Rt = pair.transformation.linear().transpose();

		const unsigned pointCount = data->size();
		const unsigned step = std::max(1u, pointCount / std::max(1u, params.informationSampleCount));

		Matrix6d information = Matrix6d::Zero();
		Matrix6d displacement = Matrix6d::Zero();
		unsigned couples = 0;

		for (unsigned i = 0; i < pointCount; i += step)
		{
			const Eigen::Vector3d P = ToEigen(*data->getPoint(i));
			const Eigen::Vector3d Q = T * P;

			unsigned nearestIndex = 0;
			const CCVector3 query(static_cast<PointCoordinateType>(Q.x()), static_cast<PointCoordinateType>(Q.y()), static_cast<PointCoordinateType>(Q.z()));
			if (!modelSearch.find(query, nearestIndex))
			{
				continue;
			}

			//point in the frame of the data scan
			const Eigen::Vector3d p = P - center;
			const Eigen::Matrix3d pHat = Hat(p);

			//mean squared displacement of the points for a perturbation of the transformation: [I, -p^]^T * [I, -p^]
			Matrix6d A;
			A.topLeftCorner<3, 3>() = Eigen::Matrix3d::Identity();
			A.topRightCorner<3, 3>() = -pHat;
			A.bottomLeftCorner<3, 3>() = pHat;
			A.bottomRightCorner<3, 3>() = -pHat * pHat;
			displacement += A;

			if (pointToPlane)
			{
				//normal in the frame of the data scan
				const Eigen::Vector3d m = Rt * ToEigen(*model->getNormal(nearestIndex));
				Vector6d a;
				a.head<3>() = m;
				a.tail<3>() = p.cross(m);
				information += a * a.transpose();
			}
			else
			{
				information += A;
			}

			++couples;
		}

		pair.couples = couples;
		if (couples < 6)
		{
			pair.registered = false;
			pair.error = "Not enough couples after registration";
			return;
		}

		//the point-to-plane couples don't constrain the sliding along the surfaces: a small part of
		//the point-to-point information is added, so that each pair constrains all the directions
		if (pointToPlane)
		{
			information += c_pointToPointRatio * displacement;
		}

		//the noise can't be lower than a fraction of the max misalignment (the RMS may be 0 with duplicate points)
		const double sigma = std::max(pair.rms, params.voxelSize * 1.0e-3);
		pair.information = information / (sigma * sigma);
		pair.displacement = displacement / couples;
	}
}

bool MultiScan::Register(	const std::vector<GenericIndexedCloudPersist*>& scans,
							const Parameters& params,
							Result& result,
							std::string& errorMessage,
							CCCoreLib::GenericProgressCallback* progressCb/*=nullptr*/)
{
	result = Result();
	errorMessage.clear();

	const size_t scanCount = scans.size();
	if (scanCount < 2)
	{
		errorMessage = "At least 2 scans are needed";
		return false;
	}
	if (params.referenceIndex >= scanCount)
	{
		errorMessage = "Invalid reference scan";
		return false;
	}
	if (!(params.voxelSize > 0))
	{
		errorMessage = "Invalid voxel size";
		return false;
	}
	for (GenericIndexedCloudPersist* scan : scans)
	{
		if (!scan || scan->size() == 0)
		{
			errorMessage = "Empty scan";
			return false;
		}
	}

	Progress progress(progressCb);

	try
	{
		//global bounding box
		Eigen::Vector3d bbMin = Eigen::Vector3d::Constant(std::numeric_limits<double>::max());
		Eigen::Vector3d bbMax = Eigen::Vector3d::Constant(-std::numeric_limits<double>::max());
		for (GenericIndexedCloudPersist* scan : scans)
		{
			CCVector3 scanMin;
			CCVector3 scanMax;
			scan->getBoundingBox(scanMin, scanMax);
			bbMin = bbMin.cwiseMin(ToEigen(scanMin));
			bbMax = bbMax.cwiseMax(ToEigen(scanMax));
		}
		if (((bbMax - bbMin) / params.voxelSize).maxCoeff() >= static_cast<double>(c_maxVoxelIndex))
		{
			errorMessage = "The voxel size is too small for the extent of the scans";
			return false;
		}

		//the poses are expressed relatively to the center of the scans (better conditioning)
		const Eigen::Vector3d center = (bbMin + bbMax) / 2;
		result.center = center;

		//1. overlapping pairs
		std::vector<Voxels> voxels(scanCount);
		for (size_t s = 0; s < scanCount; ++s)
		{
			if (!progress.update("Overlap detection", 10.0f * s / scanCount))
			{
				errorMessage = "Canceled by the user";
				return false;
			}
			ComputeVoxels(*scans[s], bbMin, params.voxelSize, voxels[s]);
		}

		for (unsigned i = 0; i < scanCount; ++i)
		{
			for (unsigned j = i + 1; j < scanCount; ++j)
			{
				double iInJ = 0.0;
				double jInI = 0.0;
				OverlapRatios(voxels[i], voxels[j], iInJ, jInI);
				if (std::max(iInJ, jInI) < params.minOverlap)
				{
					continue;
				}

				//the scan with the largest part in the overlap is registered on the other one
				PairResult pair;
				pair.data = (iInJ >= jInI ? i : j);
				pair.model = (iInJ >= jInI ? j : i);
				pair.overlap = std::max(iInJ, jInI);
				result.pairs.push_back(pair);
			}
		}

		//2. pairwise registrations (grouped by model scan, to build each octree only once)
		std::stable_sort(result.pairs.begin(), result.pairs.end(), [](const PairResult& a, const PairResult& b) { return a.model < b.model; });

		std::unique_ptr<NearestNeighbourSearch> modelSearch;
		unsigned modelSearchIndex = 0;
		for (size_t k = 0; k < result.pairs.size(); ++k)
		{
			PairResult& pair = result.pairs[k];

			if (!progress.update("Pairwise registration " + std::to_string(k + 1) + "/" + std::to_string(result.pairs.size()), 10.0f + 80.0f * k / result.pairs.size()))
			{
				errorMessage = "Canceled by the user";
				return false;
			}

			RegisterPair(scans[pair.model], voxels[pair.model], scans[pair.data], voxels[pair.data], bbMin, center, params, pair);
			if (!pair.registered)
			{
				continue;
			}

			if (!modelSearch || modelSearchIndex != pair.model)
			{
				modelSearch.reset(); //release the previous octree first
				modelSearch = std::make_unique<NearestNeighbourSearch>(scans[pair.model]);
				modelSearchIndex = pair.model;
				if (!modelSearch->build(params.voxelSize / 2))
				{
					throw std::bad_alloc();
				}
			}

			EstimateInformation(scans[pair.model], *modelSearch, scans[pair.data], center, params, pair);
		}
		modelSearch.reset();
		voxels.clear();
		voxels.shrink_to_fit();

		//3. global optimization
		if (!progress.update("Global optimization", 90.0f))
		{
			errorMessage = "Canceled by the user";
			return false;
		}

		double maxResidual = params.maxResidual;
		if (!(maxResidual > 0))
		{
			//3 times the median ICP RMS
			std::vector<double> rms;
			for (const PairResult& pair : result.pairs)
			{
				if (pair.registered)
				{
					rms.push_back(pair.rms);
				}
			}
			double medianRMS = 0.0;
			if (!rms.empty())
			{
				std::nth_element(rms.begin(), rms.begin() + rms.size() / 2, rms.end());
				medianRMS = rms[rms.size() / 2];
			}
			maxResidual = std::max(3 * medianRMS, params.voxelSize * 1.0e-3);
		}
		if (!OptimizePoses(static_cast<unsigned>(scanCount), params.referenceIndex, maxResidual, result))
		{
			errorMessage = "Global optimization failed";
			return false;
		}
	}
	catch (const std::bad_alloc&)
	{
		errorMessage = "Not enough memory";
		return false;
	}

	return true;
}

bool MultiScan::OptimizePoses(unsigned scanCount, unsigned referenceIndex, double maxResidual, Result& result)
{
	if (referenceIndex >= scanCount || !(maxResidual > 0))
	{
		return false;
	}
	for (PairResult& pair : result.pairs)
	{
		if (pair.model >= scanCount || pair.data >= scanCount || pair.model == pair.data)
		{
			return false;
		}
		pair.rejected = false;
		pair.residual = 0.0;
	}

	result.maxResidual = maxResidual;

	try
	{
		std::vector<PairResult>& pairs = result.pairs;

		std::vector<bool> active(pairs.size());
		for (size_t k = 0; k < pairs.size(); ++k)
		{
			active[k] = pairs[k].registered;
		}
		result.linked = LinkedScans(scanCount, referenceIndex, pairs, active);

		//initial poses: chained pairwise registrations (the pairs with the largest overlaps first)
		std::vector<Eigen::Isometry3d> poses = SpanningTreePoses(scanCount, referenceIndex, pairs, active);

		//robust optimization: Geman-McClure weights with graduated non-convexity (the weights are
		//progressively less tolerant), so that the wrong pairwise registrations don't pull the others
		std::vector<double> weights(pairs.size(), 1.0);
		UpdateResiduals(pairs, poses);
		double maxSquareResidual = 0.0;
		for (size_t k = 0; k < pairs.size(); ++k)
		{
			if (active[k])
			{
				maxSquareResidual = std::max(maxSquareResidual, pairs[k].residual * pairs[k].residual);
			}
		}
		const double squareScale = maxResidual * maxResidual;
		double mu = std::max(1.0, 2 * maxSquareResidual / squareScale);

		static const unsigned c_maxIterationCount = 100;
		for (unsigned iteration = 0; iteration < c_maxIterationCount; ++iteration)
		{
			double maxChange = 0.0;
			for (size_t k = 0; k < pairs.size(); ++k)
			{
				if (active[k])
				{
					const double r2 = pairs[k].residual * pairs[k].residual;
					const double weight = std::pow(mu * squareScale / (r2 + mu * squareScale), 2);
					maxChange = std::max(maxChange, std::abs(weight - weights[k]));
					weights[k] = weight;
				}
			}
			if (mu == 1.0 && iteration != 0 && maxChange < 1.0e-3)
			{
				break;
			}

			if (!Optimize(scanCount, referenceIndex, result.linked, pairs, active, weights, poses, result.optimization))
			{
				return false;
			}
			UpdateResiduals(pairs, poses);

			mu = std::max(1.0, mu / 1.4);
		}

		//the pairs that are still inconsistent are rejected (the worst first, as long as the scans stay linked)
		UpdateResiduals(pairs, poses);
		std::vector<size_t> order;
		for (size_t k = 0; k < pairs.size(); ++k)
		{
			if (active[k] && pairs[k].residual > maxResidual)
			{
				order.push_back(k);
			}
		}
		std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return pairs[a].residual > pairs[b].residual; });
		for (size_t k : order)
		{
			active[k] = false;
			if (LinkedScans(scanCount, referenceIndex, pairs, active) == result.linked)
			{
				pairs[k].rejected = true;
			}
			else
			{
				active[k] = true;
			}
		}

		//final optimization with the remaining pairs
		std::fill(weights.begin(), weights.end(), 1.0);
		if (!Optimize(scanCount, referenceIndex, result.linked, pairs, active, weights, poses, result.optimization))
		{
			return false;
		}
		UpdateResiduals(pairs, poses);

		//transformations to apply to the points
		result.transformations.resize(scanCount);
		for (unsigned s = 0; s < scanCount; ++s)
		{
			result.transformations[s] = Translation(result.center) * poses[s] * Translation(-result.center);
		}
	}
	catch (const std::bad_alloc&)
	{
		return false;
	}

	return true;
}
