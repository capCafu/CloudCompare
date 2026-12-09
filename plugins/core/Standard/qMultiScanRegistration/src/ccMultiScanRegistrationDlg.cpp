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

#include "ccMultiScanRegistrationDlg.h"

//qCC_db
#include <ccPointCloud.h>

namespace
{
	//! Last parameters (during the session)
	bool s_hasLastParameters = false;
	MultiScan::Parameters s_lastParameters;
}

ccMultiScanRegistrationDlg::ccMultiScanRegistrationDlg( const std::vector<ccPointCloud*>& clouds, QWidget* parent )
	: QDialog( parent )
	, Ui::MultiScanRegistrationDialog()
{
	setupUi( this );

	ccBBox globalBox;
	for ( ccPointCloud* cloud : clouds )
	{
		referenceComboBox->addItem( cloud->getName() );
		globalBox += cloud->getOwnBB();
	}

	if ( s_hasLastParameters )
	{
		voxelSizeDoubleSpinBox->setValue( s_lastParameters.voxelSize );
		minOverlapSpinBox->setValue( static_cast<int>( s_lastParameters.minOverlap * 100 ) );
		maxResidualDoubleSpinBox->setValue( s_lastParameters.maxResidual );
		pointToPlaneCheckBox->setChecked( s_lastParameters.pointToPlane );
		robustWeightingComboBox->setCurrentIndex( static_cast<int>( s_lastParameters.robustWeighting ) );
		samplingLimitSpinBox->setValue( static_cast<int>( s_lastParameters.samplingLimit ) );
	}
	else if ( globalBox.isValid() )
	{
		//1% of the largest dimension
		const CCVector3 diagonal = globalBox.getDiagVec();
		voxelSizeDoubleSpinBox->setValue( std::max( { diagonal.x, diagonal.y, diagonal.z } ) / 100.0 );
	}
}

MultiScan::Parameters ccMultiScanRegistrationDlg::getParameters() const
{
	MultiScan::Parameters params;
	params.voxelSize = voxelSizeDoubleSpinBox->value();
	params.minOverlap = minOverlapSpinBox->value() / 100.0;
	params.maxResidual = maxResidualDoubleSpinBox->value();
	params.pointToPlane = pointToPlaneCheckBox->isChecked();
	params.robustWeighting = static_cast<CCCoreLib::ICPRegistrationTools::ROBUST_WEIGHTING>( robustWeightingComboBox->currentIndex() );
	params.samplingLimit = static_cast<unsigned>( samplingLimitSpinBox->value() );

	s_lastParameters = params;
	s_hasLastParameters = true;

	params.referenceIndex = static_cast<unsigned>( std::max( 0, referenceComboBox->currentIndex() ) );

	return params;
}
