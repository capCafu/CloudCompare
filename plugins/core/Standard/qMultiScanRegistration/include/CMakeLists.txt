target_sources( ${PROJECT_NAME}
	PRIVATE
		${CMAKE_CURRENT_LIST_DIR}/ccMultiScanRegistrationDlg.h
		${CMAKE_CURRENT_LIST_DIR}/MultiScanRegistration.h
		${CMAKE_CURRENT_LIST_DIR}/PoseGraph.h
		${CMAKE_CURRENT_LIST_DIR}/qMultiScanRegistration.h
)

target_include_directories( ${PROJECT_NAME}
	PRIVATE
		${CMAKE_CURRENT_SOURCE_DIR}
)
