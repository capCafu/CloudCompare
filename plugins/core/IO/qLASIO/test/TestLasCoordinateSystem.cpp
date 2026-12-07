#include <LasMetadata.h>
#include <LasSaver.h>

// qCC_db
#include <ccCRS.h>
#include <ccLog.h>
#include <ccPointCloud.h>

// Qt
#include <QObject>
#include <QTemporaryDir>
#include <QTest>

// laszip
#include <laszip/laszip_api.h>

namespace
{
	// Keeps the warnings, to check the ones the saver has to emit
	class WarningLog : public ccLog
	{
	  public:
		QStringList warnings;

		void logMessage(const Message& message) override
		{
			if ((message.level & ~DEBUG_FLAG) == LOG_WARNING)
			{
				warnings << message.text;
			}
		}
	};

	WarningLog s_log;

	const QString Wkt = R"(PROJCS["WGS 84 / UTM zone 33N",GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],)"
	                    R"(PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Transverse_Mercator"],)"
	                    R"(PARAMETER["central_meridian",15],PARAMETER["scale_factor",0.9996],PARAMETER["false_easting",500000],)"
	                    R"(UNIT["metre",1],AUTHORITY["EPSG","32633"]])";

	constexpr unsigned PointCount = 3;

	constexpr laszip_U16 WktBit = 0b0001'0000;

	void FillCloud(ccPointCloud& cloud)
	{
		QVERIFY(cloud.reserve(PointCount));
		for (unsigned i = 0; i < PointCount; ++i)
		{
			cloud.addPoint(CCVector3(static_cast<PointCoordinateType>(i), 2.0f * i, 3.0f * i));
		}
	}

	void Save(ccPointCloud& cloud, const QString& fileName, laszip_U8 versionMinor)
	{
		LasSaver::Parameters params;
		params.versionMajor = 1;
		params.versionMinor = versionMinor;
		params.pointFormat  = (versionMinor >= 4 ? 6 : 1);
		params.lasScale     = CCVector3d(0.001, 0.001, 0.001);

		LasSaver saver(cloud, params);
		QCOMPARE(saver.open(fileName), CC_FERR_NO_ERROR);
		for (unsigned i = 0; i < PointCount; ++i)
		{
			QCOMPARE(saver.saveNextPoint(), CC_FERR_NO_ERROR);
		}
		QCOMPARE(saver.close(), CC_FERR_NO_ERROR);
	}

	//! Reads the header of a LAS file, then fills a cloud with its meta-data (as the LAS filter does)
	struct Reader
	{
		laszip_POINTER reader{nullptr};
		laszip_header* header{nullptr};

		bool open(const QString& fileName)
		{
			laszip_BOOL isCompressed{false};
			if (laszip_create(&reader) || laszip_open_reader(reader, qUtf8Printable(fileName), &isCompressed))
			{
				return false;
			}
			return laszip_get_header_pointer(reader, &header) == 0;
		}

		int projectionVlrCount() const
		{
			int count = 0;
			for (laszip_U32 i = 0; i < header->number_of_variable_length_records; ++i)
			{
				count += (LasMetadata::IsProjectionVlr(header->vlrs[i]) ? 1 : 0);
			}
			return count;
		}

		~Reader()
		{
			if (reader)
			{
				laszip_close_reader(reader);
				laszip_destroy(reader);
			}
		}
	};
} // namespace

// Writes the coordinate system of a cloud as a WKT VLR (LAS 1.4) and reads it back
class TestLasCoordinateSystem : public QObject
{
	Q_OBJECT

  private slots:

	void initTestCase()
	{
		ccLog::RegisterInstance(&s_log);
	}

	void roundTrip()
	{
		ccPointCloud cloud;
		FillCloud(cloud);
		ccCRS::SetWKT(cloud, Wkt);

		QTemporaryDir dir;
		const QString fileName = dir.filePath("crs.las");
		Save(cloud, fileName, 4);

		Reader reader;
		QVERIFY(reader.open(fileName));
		QVERIFY(reader.header->global_encoding & WktBit);
		QCOMPARE(reader.projectionVlrCount(), 1);

		ccPointCloud loaded;
		LasMetadata::SaveMetadataInto(*reader.header, loaded, {});
		QCOMPARE(ccCRS::GetWKT(loaded), Wkt);

		// saved again: the VLR of the original file is kept, not duplicated
		const QString resavedFileName = dir.filePath("resaved.las");
		FillCloud(loaded);
		Save(loaded, resavedFileName, 4);

		Reader resaved;
		QVERIFY(resaved.open(resavedFileName));
		QVERIFY(resaved.header->global_encoding & WktBit);
		QCOMPARE(resaved.projectionVlrCount(), 1);
	}

	void noCoordinateSystem()
	{
		ccPointCloud cloud;
		FillCloud(cloud);

		QTemporaryDir dir;
		const QString fileName = dir.filePath("none.las");
		Save(cloud, fileName, 4);

		Reader reader;
		QVERIFY(reader.open(fileName));
		QVERIFY(!(reader.header->global_encoding & WktBit));
		QCOMPARE(reader.projectionVlrCount(), 0);
	}

	void las12()
	{
		// LAS 1.2 files can't hold a WKT VLR: the user is warned
		ccPointCloud cloud;
		FillCloud(cloud);
		ccCRS::SetWKT(cloud, Wkt);

		QTemporaryDir dir;
		const QString fileName = dir.filePath("crs12.las");
		s_log.warnings.clear();
		Save(cloud, fileName, 2);
		QCOMPARE(s_log.warnings.filter("coordinate system").size(), 1);

		Reader reader;
		QVERIFY(reader.open(fileName));
		QVERIFY(!(reader.header->global_encoding & WktBit));
		QCOMPARE(reader.projectionVlrCount(), 0);
	}
};

QTEST_GUILESS_MAIN(TestLasCoordinateSystem)
#include "TestLasCoordinateSystem.moc"
