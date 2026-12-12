#include <raytracing/solver.hpp>
#include <iostream>
#include <stdexcept>
#include <cmath>

using namespace rt;
namespace {
    void check(bool condition,const char *name) {
        if (!condition) throw std::runtime_error(name);
    }
    // Independent plane wave wedge solution at kr=180, incidence azimuth 0.65.
    // Separation of variables in the exterior sector n*pi gives
    // (4/n) sum exp(-i*pi*m/(2n)) J_{m/n}(kr) sin(m*phi/n) sin(m*phi'/n).
    // For hard BC replace both sines by cosines and include m=0 at half weight.
    // Reference values evaluated with 45-digit Bessel functions through m=260*n.
    void wedge(double n,double phi,Complex soft,Complex hard) {
        const auto d = pec_diffraction(180,1,1,n*pi,0.65,phi);
        const Complex direct = phi < pi+.65 ? std::polar(1.,-180*std::cos(phi-.65)) : Complex(0);
        const Complex image = phi < pi-.65 ? std::polar(1.,-180*std::cos(phi+.65)) : Complex(0);
        const Complex phase = std::polar(1.,180.);
        const double error = std::max(std::abs((direct-image+phase*d.soft)/soft-1.),
                                      std::abs((direct+image+phase*d.hard)/hard-1.));
        check(error < (n==2 ? 1e-10 : 0.01),"Wedge field failed independent modal reference");
    }
}
int main() try {
    check(std::abs(utd_transition(.1)-Complex(.368103567800482,-.234452962292473)) < 1e-13,"Small argument");
    check(std::abs(utd_transition(35.99)-Complex(.999424814059641,-.0138530029113785)) < 1e-13,"Quadrature");
    check(std::abs(utd_transition(36)-Complex(.999425131470095,-.0138491766689432)) < 1e-13,"Asymptotics");
    wedge(2,1,{.953165730118534,-.471016531303211},{.738211080091168,1.56144058958956});
    wedge(2,pi-.65,{-.222528716152114,-.430278572556002},{-.820988785209978,-1.23143120828983});
    wedge(2,pi+.65,{-.302658794195393,-.376250513690830},{-.295801274862459,-.424902122042999});
    wedge(2,4.2,{.00528387590599857,-.0531494490452536},{.0108403921427029,-.0921897769220839});
    wedge(1.5,1,{.953099945631858,-.470556177019548},{.739257110970134,1.55416524980547});
    wedge(1.5,pi-.65,{-.222765571390920,-.428613612778151},{-.819602458193656,-1.24109566099841});
    wedge(1.5,pi+.65,{-.303380231261667,-.371101699351766},{-.293456655541077,-.441380348868496});
    wedge(1.5,4.2,{.00416370697477492,-.0450469920506911},{.0138658871549278,-.113615719725066});
    const Vec3 a(0,0,-4), b(0,4,-4), c(0,4,4), d(0,0,4);
    Scene scene;
    scene.add(Triangle{a,b,c},Material::pec());
    scene.add(Triangle{a,c,d},Material::pec());
    auto edges = pec_edges(compile_scene(scene));
    check(edges.size()==4,"Seam classified as an edge");
    SolverConfig config;
    config.maxReflections = 0;
    config.maxDiffractions = 1;
    config.maxDistance = 4.;
    const auto result = solve(scene,{{-1,.5,-.3}},{{1,.5,.3}},config);
    check(result.paths.size()==1 && result.paths[0].diffraction.has_value(),"Missing shadow path");
    const auto &path = *result.paths[0].diffraction;
    check(path.point.norm()<1e-12 && std::abs(result.paths[0].coefficient)>0,"Incorrect stationary point");
    check(std::abs(result.impulseResponse.taps[0].delay - 2*std::sqrt(1.34)/speedOfLight)<1e-18,"Edge delay");
    auto shielded = scene;
    shielded.add(Sphere{Vec3(-1,.5,-.3)*.99997,5e-6},Material::pec());
    config.refinement.tMin = 1e-4;
    check(solve(shielded,{{-1,.5,-.3}},{{1,.5,.3}},config).paths.empty(),"Blocker close to port");
    scene.add(Sphere{{-.5,.25,-.15},.1}, Material::pec());
    check(solve(scene,{{-1,.5,-.3}},{{1,.5,.3}},config).paths.empty(),"Blocked edge path");
    std::cout << "PEC half-plane, wedge and edge tests passed\n";
} catch(const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
