#include "bindings.hpp"
#include <pybind11/numpy.h>

using namespace rt;

namespace {
    py::array_t<Complex> array(const std::vector<Complex> &data, std::vector<py::ssize_t> shape) {
        py::array_t<Complex> result(shape);
        std::copy(data.begin(),data.end(),result.mutable_data());
        return result;
    }

    template<class SceneType>
    void bind_spectrum(py::module_ &m) {
        m.def("solve_spectrum", [](const SceneType &scene, const Transmitter &tx, const Receiver &rx,
                                   SolverConfig config, const std::vector<double> &f, const std::string &output,
                                   std::optional<int> diffractions, int threads, const std::string &backend) {
            if (diffractions) config.maxDiffractions = *diffractions;
            return solve_spectrum(scene,tx,rx,config,f,{output,threads,backend});
        }, "scene"_a,"tx"_a,"rx"_a,"config"_a,"frequencies_hz"_a,"output"_a="matched_port",
           "max_diffractions"_a=py::none(),"threads"_a=0,"backend"_a="cpu",py::call_guard<py::gil_scoped_release>());
    }
}

void bind_channel(py::module_ &m) {
    m.def("direct_echo", [](const Transmitter &tx, const Receiver &rx, const Vec3 &position,
                            const Eigen::Matrix2cd &scattering, const Vec3 &up, const std::vector<double> &f) {
        RadarEcho echo;
        {
            py::gil_scoped_release release;
            echo = radar_echo(tx, rx, {position, scattering, up}, f);
        }
        return py::make_tuple(array(echo.values, {py::ssize_t(f.size())}),
                              array(echo.fields, {py::ssize_t(f.size()), 3}), echo.delayS);
    });
    py::class_<Wedge>(m,"Wedge")
        .def(py::init<Vec3,Vec3,Vec3,double,std::vector<std::size_t>>(),
             "start"_a,"end"_a,"radial0"_a,"exterior_angle"_a=2*pi,"faces"_a=std::vector<std::size_t>{})
        .def_readonly("start",&Wedge::start)
        .def_readonly("end",&Wedge::end)
        .def_readonly("radial0",&Wedge::radial0)
        .def_readonly("exterior_angle",&Wedge::exteriorAngle)
        .def_readonly("faces",&Wedge::faces);
    py::class_<DiffractionPath>(m,"DiffractionPath")
        .def_readonly("tx",&DiffractionPath::tx)
        .def_readonly("rx",&DiffractionPath::rx)
        .def_readonly("point",&DiffractionPath::point)
        .def_readonly("tangent",&DiffractionPath::tangent)
        .def_readonly("edge",&DiffractionPath::edge)
        .def_readonly("before",&DiffractionPath::before)
        .def_readonly("after",&DiffractionPath::after)
        .def_readonly("incident_length",&DiffractionPath::incidentLength)
        .def_readonly("outgoing_length",&DiffractionPath::outgoingLength)
        .def_readonly("phi_incident",&DiffractionPath::phiIncident)
        .def_readonly("phi_outgoing",&DiffractionPath::phiOutgoing)
        .def_readonly("sin_beta",&DiffractionPath::sinBeta);
    py::class_<DiffractionCoefficients>(m,"DiffractionCoefficients")
        .def_readonly("soft",&DiffractionCoefficients::soft)
        .def_readonly("hard",&DiffractionCoefficients::hard);
    m.def("utd_transition",&utd_transition,"x"_a);
    m.def("pec_diffraction",&pec_diffraction,"k"_a,"reduced_distance"_a,"sin_beta"_a,
          "exterior_angle"_a,"phi_incident"_a,"phi_outgoing"_a);
    m.def("stationary_edge_path",&stationary_edge_path,"edge"_a,"tx"_a,"rx"_a,"tolerance"_a=1e-8);
    py::class_<CompiledScene>(m,"NativeScene")
        .def_property_readonly("scene",[](const CompiledScene &s) { return s.scene(); })
        .def_property_readonly("patch_ids",&CompiledScene::patch_ids)
        .def_property_readonly("planar_patches",&CompiledScene::planar_patches)
        .def_property_readonly("edges",[](const CompiledScene &s){return pec_edges(s);})
        .def("visible",&visible,"start"_a,"end"_a,"tolerance"_a=1e-8);
    m.def("compile_geometry",&compile_scene,"scene"_a,"use_bvh"_a=true,py::call_guard<py::gil_scoped_release>());
    m.def("visible",&visible,"scene"_a,"start"_a,"end"_a,"tolerance"_a=1e-8);
    m.def("visible",[](const Scene &s,const Vec3 &a,const Vec3 &b,double tolerance) {
        return visible(compile_scene(s),a,b,tolerance);
    },"scene"_a,"start"_a,"end"_a,"tolerance"_a=1e-8);
    m.def("solve_compiled",&solve_compiled,"scene"_a,"tx"_a,"rx"_a,"config"_a=SolverConfig{},
          py::call_guard<py::gil_scoped_release>());
    py::class_<Spectrum>(m,"NativeSpectrum")
        .def_readonly("frequencies_hz",&Spectrum::frequenciesHz)
        .def_readonly("delays",&Spectrum::delays)
        .def_readonly("kinds",&Spectrum::kinds)
        .def_readonly("path_ids",&Spectrum::pathIds)
        .def_readonly("warnings",&Spectrum::warnings)
        .def_readonly("result",&Spectrum::result)
        .def_readonly("backend",&Spectrum::backend)
        .def_readonly("output",&Spectrum::output)
        .def_property_readonly("values",[](const Spectrum &s) {
            return array(s.values,{py::ssize_t(s.frequenciesHz.size())});
        })
        .def_property_readonly("contributions",[](const Spectrum &s) {
            return array(s.contributions,{py::ssize_t(s.delays.size()),py::ssize_t(s.frequenciesHz.size())});
        })
        .def_property_readonly("fields",[](const Spectrum &s) {
            return array(s.fields,{py::ssize_t(s.delays.size()),py::ssize_t(s.frequenciesHz.size()),3});
        })
        .def_property_readonly("vertices",[](const Spectrum &s) {
            std::vector<std::vector<Vec3>> vertices;
            for (auto id : s.pathIds) vertices.push_back(s.result.paths[id].vertices());
            return vertices;
        });
    bind_spectrum<CompiledScene>(m);
    bind_spectrum<Scene>(m);
    m.def("evaluate_spectrum",[](const SimulationResult &result, const Transmitter &tx,const Receiver &rx,
                                 const std::vector<double> &f,const std::string &output,int threads,const std::string &backend) {
        return evaluate_spectrum(result,tx,rx,f,{output,threads,backend});
    },"result"_a,"tx"_a,"rx"_a,"frequencies_hz"_a,"output"_a="matched_port","threads"_a=0,
      "backend"_a="cpu",py::call_guard<py::gil_scoped_release>());
    m.def("frozen_response",&frozen_response,"delays"_a,"coefficients"_a,"offsets_hz"_a,
          "backend"_a="cpu","threads"_a=0,py::call_guard<py::gil_scoped_release>());
    m.def("cuda_available",&cuda_available);
    m.def("frozen_backend",&frozen_backend);
}
