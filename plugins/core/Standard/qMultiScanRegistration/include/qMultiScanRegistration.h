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

#include "ccStdPluginInterface.h"

//! Multi-scan registration plugin
/** Registers several overlapping scans at once: pairwise ICP between the
	overlapping scans, then a global optimization of all the poses.
**/
class qMultiScanRegistration : public QObject, public ccStdPluginInterface
{
	Q_OBJECT
	Q_INTERFACES( ccPluginInterface ccStdPluginInterface )
	Q_PLUGIN_METADATA( IID "cccorp.cloudcompare.plugin.qMultiScanRegistration" FILE "../info.json" )

public:
	explicit qMultiScanRegistration( QObject* parent = nullptr );
	~qMultiScanRegistration() override = default;

	// inherited from ccStdPluginInterface
	void onNewSelection( const ccHObject::Container& selectedEntities ) override;
	QList<QAction*> getActions() override;

private:
	void doAction();

	QAction* m_action = nullptr;
};
