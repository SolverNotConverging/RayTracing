#include "bindings.hpp"
#include <raytracing/layers.hpp>

void bind_layers(py::module_ &root) {
    using namespace rt::layers;
    auto m = root.def_submodule("layers", "Transmission through parallel dielectric layers");
    py::class_<Layer>(m, "Layer")
        .def(py::init<double, rt::Material>(), "thickness"_a, "material"_a)
        .def_readonly("thickness", &Layer::thickness)
        .def_readonly("material", &Layer::material);

    py::class_<Path>(m, "Path")
        .def_readonly("vertices", &Path::vertices)
        .def_readonly("regions", &Path::regions)
        .def_readonly("direction", &Path::direction)
        .def_readonly("s_axis", &Path::sAxis)
        .def_readonly("optical_path", &Path::opticalPath)
        .def_readonly("delay", &Path::delay)
        .def_readonly("spreading", &Path::spreading)
        .def_readonly("internal_reflections", &Path::internalReflections)
        .def_readonly("s", &Path::s)
        .def_readonly("p", &Path::p)
        .def("field", &Path::field, "source_farfield"_a,
             "Transport a Cartesian source far-field coefficient rE to the receiver.");

    py::class_<Response>(m, "_Response")
        .def_readonly("aligned", &Response::aligned)
        .def_readonly("paths", &Response::paths)
        .def_readonly("values", &Response::values)
        .def_readonly("contributions", &Response::contributions)
        .def_readonly("fields", &Response::fields);

    py::class_<Stack>(m, "Stack", "Parallel layers sharing a rectangular footprint. The normal u x v points into layer 0.")
        .def(py::init<rt::Rectangle, std::vector<Layer>, rt::Material>(), "front"_a, "layers"_a,
             "background"_a = rt::Material{})
        .def_property_readonly("front", &Stack::front, py::return_value_policy::copy)
        .def_property_readonly("layers", &Stack::layers)
        .def_property_readonly("background", &Stack::background)
        .def_property_readonly("thickness", &Stack::thickness)
        .def("plane_wave", &Stack::plane_wave, "cos_incidence"_a, "frequency_hz"_a,
             "Complex TE/TM reflection and transmission. Includes all internal echoes for infinite planes.")
        .def("paths", &Stack::paths, "tx_position"_a, "rx_position"_a, "frequency_hz"_a,
             "max_internal_reflections"_a = 0, py::call_guard<py::gil_scoped_release>(),
             "Finite, transmitted point paths with Snell refraction and optional internal reflections.")
        .def("_frequency_response", &Stack::frequency_response, "tx"_a, "rx"_a, "frequencies_hz"_a,
             "max_internal_reflections"_a, "matched_port"_a, py::call_guard<py::gil_scoped_release>());
}
