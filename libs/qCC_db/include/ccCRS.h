#pragma once

// ##########################################################################
// #                                                                        #
// #                              CLOUDCOMPARE                              #
// #                                                                        #
// #  This program is free software; you can redistribute it and/or modify  #
// #  it under the terms of the GNU General Public License as published by  #
// #  the Free Software Foundation; version 2 or later of the License.      #
// #                                                                        #
// #  This program is distributed in the hope that it will be useful,       #
// #  but WITHOUT ANY WARRANTY; without even the implied warranty of        #
// #  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the          #
// #  GNU General Public License for more details.                          #
// #                                                                        #
// ##########################################################################

// Local
#include "ccHObject.h"

//! Coordinate reference system (CRS) of an entity
/** The CRS is kept as a piece of meta-data (WKT string), so that it is saved
    in BIN files and copied to the entities derived from this one (clones,
    subsampled or segmented clouds, etc.). It is read from and written to the
    file formats that support it.
**/
namespace ccCRS
{
	//! Meta-data key of the CRS (WKT string)
	constexpr char MetaDataKey[] = "CRS";

	//! Returns the CRS of an entity (WKT), or an empty string if it has none
	inline QString GetWKT(const ccObject& object)
	{
		return object.getMetaData(MetaDataKey).toString();
	}

	//! Sets the CRS of an entity (an empty string removes it)
	inline void SetWKT(ccObject& object, const QString& wkt)
	{
		const QString trimmed = wkt.trimmed();
		if (trimmed.isEmpty())
		{
			object.removeMetaData(MetaDataKey);
		}
		else
		{
			object.setMetaData(MetaDataKey, trimmed);
		}
	}

	//! Returns the CRS of an entity or, if it has none, the first one found among its children
	inline QString FindWKT(const ccHObject& entity)
	{
		QString wkt = GetWKT(entity);
		for (unsigned i = 0; wkt.isEmpty() && i < entity.getChildrenNumber(); ++i)
		{
			wkt = FindWKT(*entity.getChild(i));
		}
		return wkt;
	}

	//! Returns the name of a CRS (the first quoted string of its WKT)
	inline QString GetName(const QString& wkt)
	{
		const int start = wkt.indexOf('"');
		const int end   = (start < 0 ? -1 : wkt.indexOf('"', start + 1));
		return (end > start + 1 ? wkt.mid(start + 1, end - start - 1) : wkt);
	}
} // namespace ccCRS
