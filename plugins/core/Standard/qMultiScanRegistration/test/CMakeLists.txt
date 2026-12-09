find_package( Qt6 REQUIRED COMPONENTS Test )

# the plugin is a shared library that exports nothing: the tests build the sources they need
add_executable( TestPoseGraph )

target_sources( TestPoseGraph
	PRIVATE
		${CMAKE_CURRENT_LIST_DIR}/TestPoseGraph.cpp
		${CMAKE_CURRENT_LIST_DIR}/../src/PoseGraph.cpp
)

target_include_directories( TestPoseGraph
	PRIVATE
		${CMAKE_CURRENT_LIST_DIR}/../include
)

target_link_libraries( TestPoseGraph
	PRIVATE
		Eigen3::Eigen
		Qt6::Test
)

add_test( NAME TestPoseGraph COMMAND TestPoseGraph )

add_executable( TestMultiScanRegistration )

target_sources( TestMultiScanRegistration
	PRIVATE
		${CMAKE_CURRENT_LIST_DIR}/TestMultiScanRegistration.cpp
		${CMAKE_CURRENT_LIST_DIR}/../src/MultiScanRegistration.cpp
		${CMAKE_CURRENT_LIST_DIR}/../src/PoseGraph.cpp
)

target_include_directories( TestMultiScanRegistration
	PRIVATE
		${CMAKE_CURRENT_LIST_DIR}/../include
)

target_link_libraries( TestMultiScanRegistration
	PRIVATE
		CCCoreLib
		Eigen3::Eigen
		Qt6::Test
)

add_test( NAME TestMultiScanRegistration COMMAND TestMultiScanRegistration )
