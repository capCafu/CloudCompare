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

#include "qMultiScanRegistration.h"

#include "ccMultiScanRegistrationDlg.h"
#include "MultiScanRegistration.h"

//qCC_db
#include <ccOctree.h>
#include <ccPointCloud.h>
#include <ccProgressDialog.h>

//Qt
#include <QAction>
#include <QMainWindow>

namespace
{
	const char c_logPrefix[] = "[MultiScanRegistration] ";
}

qMultiScanRegistration::qMultiScanRegistration( QObject* parent )
	: QObject( parent )
	, ccStdPluginInterface( ":/CC/plugin/qMultiScanRegistration/info.json" )
{
}

void qMultiScanRegistration::onNewSelection( const ccHObject::Container& selectedEntities )
{
	if ( m_action == nullptr )
	{
		return;
	}

	unsigned cloudCount = 0;
	for ( ccHObject* entity : selectedEntities )
	{
		if ( entity && entity->isA( CC_TYPES::POINT_CLOUD ) )
		{
			++cloudCount;
		}
	}

	m_action->setEnabled( cloudCount >= 2 );
}

QList<QAction*> qMultiScanRegistration::getActions()
{
	if ( !m_action )
	{
		m_action = new QAction( getName(), this );
		m_action->setToolTip( getDescription() );
		m_action->setIcon( getIcon() );

		connect( m_action, &QAction::triggered, this, &qMultiScanRegistration::doAction );
	}

	return { m_action };
}

void qMultiScanRegistration::doAction()
{
	if ( m_app == nullptr )
	{
		Q_ASSERT( false );
		return;
	}

	QWidget* parent = m_app->getMainWindow();

	std::vector<ccPointCloud*> clouds;
	for ( ccHObject* entity : m_app->getSelectedEntities() )
	{
		if ( entity && entity->isA( CC_TYPES::POINT_CLOUD ) )
		{
			clouds.push_back( static_cast<ccPointCloud*>( entity ) );
		}
	}
	if ( clouds.size() < 2 )
	{
		m_app->dispToConsole( tr( "Select at least 2 clouds" ), ccMainAppInterface::ERR_CONSOLE_MESSAGE );
		return;
	}

	for ( ccPointCloud* cloud : clouds )
	{
		//the coordinates of the clouds must be in the same frame
		if ( ( cloud->getGlobalShift() - clouds.front()->getGlobalShift() ).norm2() != 0 || cloud->getGlobalScale() != clouds.front()->getGlobalScale() )
		{
			m_app->dispToConsole( tr( "The clouds must have the same global shift and scale" ), ccMainAppInterface::ERR_CONSOLE_MESSAGE );
			return;
		}

		//each cloud is transformed with its children
		for ( ccPointCloud* other : clouds )
		{
			if ( other != cloud && cloud->isAncestorOf( other ) )
			{
				m_app->dispToConsole( tr( "The cloud '%1' is a child of the cloud '%2'" ).arg( other->getName(), cloud->getName() ), ccMainAppInterface::ERR_CONSOLE_MESSAGE );
				return;
			}
		}
	}

	ccMultiScanRegistrationDlg dlg( clouds, parent );
	if ( !dlg.exec() )
	{
		return;
	}
	const MultiScan::Parameters params = dlg.getParameters();

	//normals for the point-to-plane metric
	if ( params.pointToPlane )
	{
		for ( ccPointCloud* cloud : clouds )
		{
			if ( cloud->hasNormals() )
			{
				continue;
			}

			const PointCoordinateType radius = ccOctree::GuessBestRadiusAutoComputeOctree( cloud, ccOctree::BestRadiusParams(), parent );
			if ( radius <= 0 )
			{
				m_app->dispToConsole( tr( "Failed to compute the normals of the cloud '%1'" ).arg( cloud->getName() ), ccMainAppInterface::ERR_CONSOLE_MESSAGE );
				return;
			}

			ccProgressDialog normalsProgress( true, parent );
			if ( !cloud->computeNormalsWithOctree( CCCoreLib::LS, ccNormalVectors::UNDEFINED, radius, &normalsProgress ) )
			{
				m_app->dispToConsole( tr( "Failed to compute the normals of the cloud '%1'" ).arg( cloud->getName() ), ccMainAppInterface::ERR_CONSOLE_MESSAGE );
				return;
			}
			m_app->dispToConsole( c_logPrefix + tr( "Normals computed for the cloud '%1' (radius: %2)" ).arg( cloud->getName() ).arg( radius ) );
		}
	}

	std::vector<CCCoreLib::GenericIndexedCloudPersist*> scans( clouds.begin(), clouds.end() );
	MultiScan::Result result;
	std::string errorMessage;
	{
		ccProgressDialog progress( true, parent );
		if ( !MultiScan::Register( scans, params, result, errorMessage, &progress ) )
		{
			m_app->dispToConsole( c_logPrefix + QString::fromStdString( errorMessage ), ccMainAppInterface::ERR_CONSOLE_MESSAGE );
			return;
		}
	}

	//report
	m_app->dispToConsole( c_logPrefix + tr( "%1 clouds, %2 overlapping pairs (reference: '%3', max residual: %4)" ).arg( clouds.size() ).arg( result.pairs.size() ).arg( clouds[params.referenceIndex]->getName() ).arg( result.maxResidual ) );
	for ( const MultiScan::PairResult& pair : result.pairs )
	{
		const QString pairName = QString( "'%1' -> '%2'" ).arg( clouds[pair.data]->getName(), clouds[pair.model]->getName() );
		if ( !pair.registered )
		{
			m_app->dispToConsole( c_logPrefix + tr( "Pair %1: %2" ).arg( pairName, QString::fromStdString( pair.error ) ), ccMainAppInterface::WRN_CONSOLE_MESSAGE );
		}
		else
		{
			const QString text = tr( "Pair %1: overlap %2%, ICP RMS %3, residual %4" ).arg( pairName ).arg( qRound( pair.overlap * 100 ) ).arg( pair.rms ).arg( pair.residual );
			if ( pair.rejected )
			{
				m_app->dispToConsole( c_logPrefix + text + tr( " (rejected: inconsistent with the other pairs)" ), ccMainAppInterface::WRN_CONSOLE_MESSAGE );
			}
			else
			{
				m_app->dispToConsole( c_logPrefix + text );
			}
		}
	}

	//apply the transformations
	for ( size_t s = 0; s < clouds.size(); ++s )
	{
		ccPointCloud* cloud = clouds[s];
		if ( !result.linked[s] )
		{
			m_app->dispToConsole( c_logPrefix + tr( "The cloud '%1' doesn't overlap the others enough: it was not moved" ).arg( cloud->getName() ), ccMainAppInterface::WRN_CONSOLE_MESSAGE );
			continue;
		}
		if ( s == params.referenceIndex )
		{
			continue;
		}

		const Eigen::Matrix4d matrix = result.transformations[s].matrix(); //column-major, as ccGLMatrix
		const ccGLMatrixd transformation( matrix.data() );
		const ccGLMatrix glTransformation( matrix.data() );

		//the cloud is temporarily detached, as its octree will be deleted
		ccMainAppInterface::ccHObjectContext context = m_app->removeObjectTemporarilyFromDBTree( cloud );
		cloud->applyGLTransformation_recursive( &glTransformation );
		m_app->putObjectBackIntoDBTree( cloud, context );

		m_app->dispToConsole( c_logPrefix + tr( "Transformation applied to the cloud '%1':" ).arg( cloud->getName() ) );
		m_app->dispToConsole( transformation.toString( 12, ' ' ) );
	}

	m_app->refreshAll();
	m_app->updateUI();
}
