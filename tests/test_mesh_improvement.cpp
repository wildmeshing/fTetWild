#include <catch2/catch_all.hpp>
#include <floattetwild/MeshImprovement.h>

#include <cstdio>
#include <fstream>
#include <string>

#ifdef _WIN32
#include <direct.h>
#include <process.h>
#else
#include <sys/stat.h>
#include <unistd.h>
#endif

using namespace floatTetWild;

namespace {
// An empty output path would write directly into the working directory.
struct SurfaceDirectory
{
#ifdef _WIN32
    const std::string name = "tracked_surface_" + std::to_string(_getpid());
    SurfaceDirectory()
    {
        REQUIRE(_mkdir(name.c_str()) == 0);
        REQUIRE(_chdir(name.c_str()) == 0);
    }
#else
    const std::string name = "tracked_surface_" + std::to_string(getpid());
    SurfaceDirectory()
    {
        REQUIRE(mkdir(name.c_str(), 0700) == 0);
        REQUIRE(chdir(name.c_str()) == 0);
    }
#endif

    ~SurfaceDirectory()
    {
        std::remove("__tracked_surface.stl");
        std::remove("out__tracked_surface.stl");
#ifdef _WIN32
        if (_chdir("..") == 0)
            _rmdir(name.c_str());
#else
        if (chdir("..") == 0)
            rmdir(name.c_str());
#endif
    }
};
}  // namespace

TEST_CASE("Tracked surface extraction respects intermediate output settings", "[mesh_improvement]")
{
    SurfaceDirectory directory;
    Mesh mesh;
    mesh.tet_vertices.emplace_back(Vector3(0, 0, 0));
    mesh.tet_vertices.emplace_back(Vector3(1, 0, 0));
    mesh.tet_vertices.emplace_back(Vector3(0, 1, 0));
    mesh.tet_vertices.emplace_back(Vector3(0, 0, 1));
    mesh.tets.emplace_back(0, 1, 2, 3);
    mesh.tets.front().is_surface_fs[3] = 0;

    mesh.params.output_path = "out";
    mesh.params.log_level = 2;
    bool expect_file = false;
    SECTION("No output path") { mesh.params.output_path.clear(); }
    SECTION("Quiet mode") { mesh.params.is_quiet = true; }
    SECTION("Intermediate output disabled") { mesh.params.log_level = GENERATE(3, 4, 5, 6); }
    SECTION("Intermediate output enabled") { expect_file = true; }

    Eigen::Matrix<Scalar, Eigen::Dynamic, 3> V_sf;
    Eigen::Matrix<int, Eigen::Dynamic, 3> F_sf;
    get_tracked_surface(mesh, V_sf, F_sf);

    CHECK_FALSE(std::ifstream("__tracked_surface.stl").good());
    CHECK(std::ifstream("out__tracked_surface.stl").good() == expect_file);
    REQUIRE(V_sf.rows() == 3);
    REQUIRE(F_sf.rows() == 1);
    for (int i = 0; i < 3; ++i) {
        const int index = F_sf(0, i);
        REQUIRE(index >= 0);
        REQUIRE(index < V_sf.rows());
        CHECK(V_sf.row(index).transpose().isApprox(mesh.tet_vertices[i].pos));
    }
}
