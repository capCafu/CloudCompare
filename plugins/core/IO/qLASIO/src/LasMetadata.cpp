#include "LasMetadata.h"

#include "LasDetails.h"

// qCC_db
#include <ccCRS.h>
#include <ccPointCloud.h>

// System
#include <cstring>
#include <limits>

namespace LasMetadata
{
	static constexpr size_t SYSTEM_IDENTIFIER_SIZE = 32;

	//! User ID of the VLRs describing the coordinate system
	static const char ProjectionVLR[] = "LASF_Projection";

	//! Record ID of the VLR holding the coordinate system as OGC WKT
	static constexpr laszip_U16 WktRecordID = 2112;

	bool IsProjectionVlr(const laszip_vlr_struct& vlr)
	{
		return QByteArray(vlr.user_id, static_cast<int>(qstrnlen(vlr.user_id, sizeof(vlr.user_id)))) == ProjectionVLR;
	}

	QString WktFromVlr(const laszip_vlr_struct& vlr)
	{
		if (!IsProjectionVlr(vlr) || vlr.record_id != WktRecordID || !vlr.data)
		{
			return {};
		}

		// the string is null-terminated
		const char* text = reinterpret_cast<const char*>(vlr.data);
		return QString::fromUtf8(text, static_cast<qsizetype>(qstrnlen(text, vlr.record_length_after_header))).trimmed();
	}

	bool InitWktVlr(laszip_vlr_struct& vlr, const QString& wkt)
	{
		const QByteArray text = wkt.toUtf8();
		if (text.isEmpty() || text.size() >= std::numeric_limits<laszip_U16>::max())
		{
			// empty, or too long for a VLR
			return false;
		}

		vlr = laszip_vlr_struct{};
		strncpy(vlr.user_id, ProjectionVLR, sizeof(vlr.user_id));
		vlr.record_id = WktRecordID;
		strncpy(vlr.description, "OGC Coordinate System WKT", sizeof(vlr.description));
		vlr.record_length_after_header = static_cast<laszip_U16>(text.size() + 1); // with the null terminator
		vlr.data                       = new laszip_U8[vlr.record_length_after_header]();
		std::memcpy(vlr.data, text.constData(), text.size());
		return true;
	}

	void SaveMetadataInto(const laszip_header&                    header,
	                      ccPointCloud&                           pointCloud,
	                      const std::vector<LasExtraScalarField>& extraScalarFields)
	{
		pointCloud.setMetaData(LasMetadata::X_SCALE, header.x_scale_factor);
		pointCloud.setMetaData(LasMetadata::Y_SCALE, header.y_scale_factor);
		pointCloud.setMetaData(LasMetadata::Z_SCALE, header.z_scale_factor);

		pointCloud.setMetaData(LasMetadata::X_OFFSET, header.x_offset);
		pointCloud.setMetaData(LasMetadata::Y_OFFSET, header.y_offset);
		pointCloud.setMetaData(LasMetadata::Z_OFFSET, header.z_offset);

		pointCloud.setMetaData(LasMetadata::VERSION_MAJOR, header.version_major);
		pointCloud.setMetaData(LasMetadata::VERSION_MINOR, header.version_minor);
		pointCloud.setMetaData(LasMetadata::POINT_FORMAT, header.point_data_format);
		pointCloud.setMetaData(LasMetadata::GLOBAL_ENCODING, header.global_encoding);

		QByteArray projectUUID;
		projectUUID.reserve(16);
		projectUUID.append(reinterpret_cast<const char*>(&header.project_ID_GUID_data_1), 4);
		projectUUID.append(reinterpret_cast<const char*>(&header.project_ID_GUID_data_2), 2);
		projectUUID.append(reinterpret_cast<const char*>(&header.project_ID_GUID_data_3), 2);
		projectUUID.append(reinterpret_cast<const char*>(&header.project_ID_GUID_data_4), 8);
		assert(projectUUID.size() == 16);
		pointCloud.setMetaData(LasMetadata::PROJECT_UUID, std::move(projectUUID));

		if (header.system_identifier[0] != 0)
		{
			pointCloud.setMetaData(LasMetadata::SYSTEM_IDENTIFIER, QString::fromLatin1(header.system_identifier, SYSTEM_IDENTIFIER_SIZE));
		}

		if (header.number_of_variable_length_records > 0)
		{
			LasVlr vlrs(header);
			vlrs.extraScalarFields = std::move(extraScalarFields);
			pointCloud.setMetaData(LasMetadata::VLRS, QVariant::fromValue(vlrs));

			// the coordinate system (if stored as WKT)
			for (const laszip_vlr_struct& vlr : vlrs.vlrs)
			{
				const QString wkt = WktFromVlr(vlr);
				if (!wkt.isEmpty())
				{
					ccCRS::SetWKT(pointCloud, wkt);
					break;
				}
			}
		}
	}

	bool LoadProjectUUID(const ccPointCloud& pointCloud, laszip_header& header)
	{
		if (pointCloud.hasMetaData(LasMetadata::PROJECT_UUID))
		{
			QVariant   value     = pointCloud.getMetaData(LasMetadata::PROJECT_UUID);
			QByteArray byteArray = value.toByteArray();
			if (byteArray.size() != 16)
			{
				ccLog::Warning("[LAS] Invalid project UUID meta data");
				return false;
			}

			const char* bufferData = byteArray.data();

			// 1st block (32 bits)
			header.project_ID_GUID_data_1 = *(const laszip_U32*)bufferData;
			bufferData += 4;
			// 2nd block (16 bits)
			header.project_ID_GUID_data_2 = *(const laszip_U16*)bufferData;
			bufferData += 2;
			// 3rd block (16 bits)
			header.project_ID_GUID_data_3 = *(const laszip_U16*)bufferData;
			bufferData += 2;
			// 4th block (8 * 8 bits)
			memcpy(header.project_ID_GUID_data_4, bufferData, 8);

			return true;
		}

		return false;
	}

	bool LoadVlrs(const ccPointCloud& pointCloud, LasVlr& vlr)
	{
		QVariant value;
		if (pointCloud.hasMetaData(LasMetadata::VLRS))
		{
			value = pointCloud.getMetaData(LasMetadata::VLRS);
		}
		// specific case to manage a typo in the code in 2.14.beta
		else if (pointCloud.hasMetaData("LAS.variableLenghtRecords"))
		{
			value = pointCloud.getMetaData("LAS.variableLenghtRecords");
		}
		else
		{
			return false;
		}

		if (value.canConvert<LasVlr>())
		{
			vlr = value.value<LasVlr>();
			return true;
		}
		else
		{
			return false;
		}
	}

	bool LoadScaleFrom(const ccPointCloud& pointCloud, CCVector3d& scale)
	{
		bool hasScaleMetaData = false;
		scale.x               = pointCloud.getMetaData(LasMetadata::X_SCALE).toDouble(&hasScaleMetaData);
		if (hasScaleMetaData)
		{
			scale.y = pointCloud.getMetaData(LasMetadata::Y_SCALE).toDouble(&hasScaleMetaData);
			if (hasScaleMetaData)
			{
				scale.z = pointCloud.getMetaData(LasMetadata::Z_SCALE).toDouble(&hasScaleMetaData);
			}
		}
		return hasScaleMetaData;
	}

	bool LoadOffsetFrom(const ccPointCloud& pointCloud, CCVector3d& offset)
	{
		bool hasOffsetMetaData = false;
		offset.x               = pointCloud.getMetaData(LasMetadata::X_OFFSET).toDouble(&hasOffsetMetaData);
		if (hasOffsetMetaData)
		{
			offset.y = pointCloud.getMetaData(LasMetadata::Y_OFFSET).toDouble(&hasOffsetMetaData);
			if (hasOffsetMetaData)
			{
				offset.z = pointCloud.getMetaData(LasMetadata::Z_OFFSET).toDouble(&hasOffsetMetaData);
			}
		}
		return hasOffsetMetaData;
	}

	bool LoadLasVersionFrom(const ccPointCloud& pointCloud, LasDetails::LasVersion& version)
	{
		bool ok            = false;
		int  pointFormatId = pointCloud.getMetaData(LasMetadata::POINT_FORMAT).toInt(&ok);
		if (!ok)
		{
			return false;
		}

		int versionMajor = pointCloud.getMetaData(LasMetadata::VERSION_MAJOR).toInt(&ok);
		if (!ok)
		{
			return false;
		}

		int versionMinor = pointCloud.getMetaData(LasMetadata::VERSION_MINOR).toInt(&ok);
		if (!ok)
		{
			return false;
		}
		// TODO
		// version.majorVersion = versionMajor;
		version.minorVersion = versionMinor;
		version.pointFormat  = pointFormatId;
		return true;
	}

	bool LoadGlobalEncoding(const ccPointCloud& pointCloud, uint16_t& outGlobalEncoding)
	{
		outGlobalEncoding = 0;

		bool ok             = false;
		uint globalEncoding = pointCloud.getMetaData(LasMetadata::GLOBAL_ENCODING).toUInt(&ok);
		if (!ok)
		{
			return false;
		}

		if (globalEncoding <= 65535)
		{
			outGlobalEncoding = static_cast<uint16_t>(globalEncoding);
			return true;
		}
		else
		{
			ccLog::Warning("[LAS] Invalid global encoding value: " + QString::number(globalEncoding));
			return false;
		}
	}

} // namespace LasMetadata
