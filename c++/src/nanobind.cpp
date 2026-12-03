#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <nanobind/ndarray.h>
#include "roms_clim_utils.h"
#include "roms_forcing_utils.h"
#include "roms_interp_utils.h"

namespace nb = nanobind;
using namespace nb::literals;

// nanobind code for Python binding:
NB_MODULE(romspy_utils, m) {
    nb::module_ m1 = m.def_submodule("frc");
    nb::class_<ROMS_forcing>(m1, "ROMS_frc")
        .def(nb::init<const std::string,const std::string,const std::string,bool>())
        .def("rel_humidity", &ROMS_forcing::rel_humidity)
        .def("wind_stress", &ROMS_forcing::wind_stress)
        .def("make_river_freshwater", &ROMS_forcing::make_river_freshwater)
        .def("make_seaice_correction", &ROMS_forcing::make_seaice_correction)
        .def("make_river_NPinput", &ROMS_forcing::make_river_NPinput);
    //m.def("rel_humidity", &rel_humidity, "outfile"_a, "year"_a, "t2m_file"_a, "d2m_file"_a,
    //    "Computes relative humidity according to the recommendation of the ERA5 documentation.");
    m1.doc() = "Class for creating ROMS forcing files";

    nb::module_ m2 = m.def_submodule("clim");
    nb::class_<ROMS_clim>(m2, "ROMS_clim")
        .def(nb::init<const std::string,const std::string,const std::string,bool>())
        .def("add_Alk", &ROMS_clim::add_Alk)
        .def("calc_dic_loop", &ROMS_clim::calc_dic_loop);
    m2.doc() = "Class for creating ROMS boundary and initial files";

    nb::module_ m3 = m.def_submodule("vertint");
    nb::class_<ROMS_vertint>(m3, "ROMS_vertint")
        .def(nb::init<bool>(), nb::arg("verbose"))
        .def("create_weights", &ROMS_vertint::create_weights, nb::arg("depth_in"), nb::arg("depth_at_each_point"),
          "Return (level, percent) for interpolating from depth_in onto depth_at_each_point.")
        .def("apply_weights", &ROMS_vertint::apply_weights, nb::arg("level"), nb::arg("percent"), nb::arg("from_arr"),
          "Interpolate from_arr (z, y, x) using weights from create_weights.");
    m3.doc() = "Class for vertical interpolations to ROMS sigma levels";
}