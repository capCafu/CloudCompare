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

#include "MultiScanRegistration.h"

#include "ui_multiScanRegistrationDlg.h"

//Qt
#include <QDialog>

class ccPointCloud;

//! Multi-scan registration dialog
class ccMultiScanRegistrationDlg : public QDialog, public Ui::MultiScanRegistrationDialog
{
	Q_OBJECT

public:
	ccMultiScanRegistrationDlg( const std::vector<ccPointCloud*>& clouds, QWidget* parent = nullptr );

	//! Returns the parameters (and remembers them for the next time)
	MultiScan::Parameters getParameters() const;
};
