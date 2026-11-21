// qCC_db
#include <ccPointCloud.h>
#include <ccRasterGrid.h>
#include <ccScalarField.h>

// CCCoreLib
#include <ReferenceCloud.h>

// Qt
#include <QObject>
#include <QTest>

// System
#include <cmath>
#include <memory>
#include <vector>

static constexpr double GridStep = 0.5;

//! Creates a 10 x 10 terrain-like cloud (normals, colors and a scalar field) with a hole in the middle
/** The hole leaves empty raster cells, so that filling them adds new points to a resampled cloud.
 **/
static ccPointCloud* CreateCloudWithHole()
{
	std::unique_ptr<ccPointCloud> cloud(new ccPointCloud("terrain"));

	static constexpr unsigned Side = 41; // one point every 0.25 m
	cloud->reserve(Side * Side);
	cloud->reserveTheRGBTable();
	cloud->reserveTheNormsTable();
	for (unsigned j = 0; j < Side; ++j)
	{
		for (unsigned i = 0; i < Side; ++i)
		{
			const float x = i * 0.25f;
			const float y = j * 0.25f;
			if (std::hypot(x - 5.0f, y - 5.0f) < 2.0f)
			{
				continue; // the hole
			}
			cloud->addPoint(CCVector3(x, y, 0.5f * std::sin(x) * std::cos(y)));
			cloud->addColor(static_cast<ColorCompType>(i * 6), static_cast<ColorCompType>(j * 6), 128);
			CCVector3 N(0.1f * std::cos(x), 0.1f * std::sin(y), 1.0f);
			N.normalize();
			cloud->addNorm(N);
		}
	}

	int  sfIndex = cloud->addScalarField("intensity");
	auto sf      = cloud->getScalarField(sfIndex);
	for (unsigned i = 0; i < cloud->size(); ++i)
	{
		sf->setValue(i, 100.0 + i);
	}
	sf->computeMinAndMax();

	return cloud.release();
}

class TestRasterGrid : public QObject
{
	Q_OBJECT

  private Q_SLOTS:
	void testResampledCloudWithFilledCells_data();
	void testResampledCloudWithFilledCells();
};

void TestRasterGrid::testResampledCloudWithFilledCells_data()
{
	QTest::addColumn<int>("fillOption");

	QTest::newRow("minimum height") << static_cast<int>(ccRasterGrid::FILL_MINIMUM_HEIGHT);
	QTest::newRow("average height") << static_cast<int>(ccRasterGrid::FILL_AVERAGE_HEIGHT);
	QTest::newRow("maximum height") << static_cast<int>(ccRasterGrid::FILL_MAXIMUM_HEIGHT);
	QTest::newRow("custom height") << static_cast<int>(ccRasterGrid::FILL_CUSTOM_HEIGHT);
}

// Regression test for issue #2542: with the 'resample input cloud' option, the points added for the
// filled empty cells must get every per-point attribute of the resampled cloud (normals included),
// otherwise cloning, segmenting or saving the resulting cloud crashes.
void TestRasterGrid::testResampledCloudWithFilledCells()
{
	QFETCH(int, fillOption);

	std::unique_ptr<ccPointCloud> cloud(CreateCloudWithHole());
	QVERIFY(cloud->hasNormals());
	QVERIFY(cloud->hasColors());

	const unsigned char Z      = 2;
	const ccBBox        box    = cloud->getOwnBB();
	unsigned            width  = 0;
	unsigned            height = 0;
	QVERIFY(ccRasterGrid::ComputeGridSize(Z, box, GridStep, width, height));

	ccRasterGrid grid;
	CCVector3d   minCorner = box.minCorner();
	QVERIFY(grid.init(width, height, GridStep, minCorner));
	QVERIFY(grid.fillWith(cloud.get(), Z, ccRasterGrid::PROJ_MINIMUM_VALUE));
	grid.fillEmptyCells(static_cast<ccRasterGrid::EmptyCellFillOption>(fillOption), /*customCellHeight=*/0.25);
	QVERIFY(grid.nonEmptyCellCount < grid.validCellCount); // some empty cells have been filled

	const std::vector<ccRasterGrid::ExportableFields> exportedStatistics{ccRasterGrid::PER_CELL_VALUE};

	std::unique_ptr<ccPointCloud> raster(grid.convertToCloud(/*exportHeightStats=*/true,
	                                                         /*exportSFStats=*/false,
	                                                         exportedStatistics,
	                                                         /*projectSFs=*/false,
	                                                         /*projectColors=*/false,
	                                                         /*resampleInputCloudXY=*/true,
	                                                         /*resampleInputCloudZ=*/true,
	                                                         cloud.get(),
	                                                         Z,
	                                                         box,
	                                                         /*percentileValue=*/50.0,
	                                                         /*exportToOriginalCS=*/true,
	                                                         /*appendGridSizeToSFNames=*/false));
	QVERIFY(raster);
	QCOMPARE(raster->size(), grid.validCellCount);

	// every per-point attribute must cover every point
	QVERIFY(raster->hasNormals());
	QCOMPARE(raster->normals()->currentSize(), raster->size());
	QVERIFY(raster->hasColors());
	QCOMPARE(static_cast<unsigned>(raster->rgbaColors()->size()), raster->size());
	for (unsigned k = 0; k < raster->getNumberOfScalarFields(); ++k)
	{
		QCOMPARE(raster->getScalarField(static_cast<int>(k))->currentSize(), raster->size());
	}

	// the points of the filled cells (added at the end) get the raster 'up' direction
	QVERIFY(raster->getPointNormal(raster->size() - 1).z > 0.99f);

	// the operations reported in #2542 must work: cloning (append) and segmenting (partialClone)
	std::unique_ptr<ccPointCloud> clone(raster->cloneThis());
	QVERIFY(clone);
	QCOMPARE(clone->size(), raster->size());
	QVERIFY(clone->hasNormals());

	CCCoreLib::ReferenceCloud allPoints(raster.get());
	QVERIFY(allPoints.addPointIndex(0, raster->size()));
	std::unique_ptr<ccPointCloud> segmented(raster->partialClone(&allPoints));
	QVERIFY(segmented);
	QCOMPARE(segmented->size(), raster->size());
	QVERIFY(segmented->hasNormals());
}

QTEST_GUILESS_MAIN(TestRasterGrid)
#include "TestRasterGrid.moc"
