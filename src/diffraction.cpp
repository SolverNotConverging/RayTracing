#include <raytracing/solver.hpp>
#include "scene_data.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>

namespace rt {
namespace {
    constexpr double weld = 1e-9; // match the planar patch tolerance
    void warn(std::vector<std::string> *out, const std::string &message) {
        if (out && std::find(out->begin(), out->end(), message) == out->end()) out->push_back(message);
    }

    // A straight segment can border at most two distinct half-faces.
    struct Side { std::size_t id; Vec3 inward; };
    struct Segment { Vec3 start, end; std::vector<Side> sides; };

    std::vector<Vec3> polygon(const Surface &s) {
        if (const auto *r = std::get_if<Rectangle>(&s)) {
            const Vec3 u = r->halfWidth*r->u, v = r->halfHeight*r->v;
            return {r->center-u-v, r->center+u-v, r->center+u+v, r->center-u+v};
        }
        if (const auto *t = std::get_if<Triangle>(&s)) return {t->a, t->b, t->c};
        return {};
    }

    // Combine contiguous pieces of the same physical edge. This keeps a
    // stationary point at a subdivision vertex from becoming two endpoints.
    bool join(Wedge &a, const Wedge &b) {
        if (a.faces != b.faces || (a.radial0-b.radial0).norm() > weld ||
            std::abs(a.exteriorAngle-b.exteriorAngle) > weld) return false;
        const Vec3 da = (a.end-a.start).normalized(), db = (b.end-b.start).normalized();
        if (da.cross(db).norm() > weld) return false;
        const Vec3 &lo = da.dot(db) > 0 ? b.start : b.end, &hi = da.dot(db) > 0 ? b.end : b.start;
        if ((a.end-lo).norm() <= weld) a.end = hi;
        else if ((a.start-hi).norm() <= weld) a.start = lo;
        else return false;
        return true;
    }
}

static std::vector<Wedge> build_edges(const CompiledScene &compiled, std::vector<std::string> *warnings) {
    const auto &scene = compiled.scene();
    const auto &ids = compiled.patch_ids();
    std::vector<Vec3> vertices;
    // Order the nodes spatially. Weld only genuinely nearby endpoints.
    // Use an oblique projection so axis-aligned walls do not collapse into
    // a single bin. Only the full 3D distance decides which nodes to weld.
    const Vec3 axis = Vec3(1, std::sqrt(2.), std::sqrt(3.)).normalized();
    std::multimap<double, std::size_t> ordered;
    const auto node = [&](const Vec3 &p) {
        const double key = axis.dot(p);
        for (auto i = ordered.lower_bound(key-weld); i != ordered.end() && i->first <= key+weld; ++i)
            if ((vertices[i->second]-p).norm() <= weld) return i->second;
        auto index = vertices.size();
        vertices.push_back(p);
        ordered.emplace(key,index);
        return index;
    };
    std::vector<Segment> raw;
    for (std::size_t i = 0; i < scene.surfaces().size(); ++i) {
        const auto &surface = scene.surfaces()[i];
        auto v = polygon(surface);
        if (std::holds_alternative<Disk>(surface) || std::holds_alternative<Cylinder>(surface))
            warn(warnings, "Curved rim diffraction is not included");
        if (v.empty()) continue;
        const Vec3 centre = (v[0]+v[1]+v[2])/3;
        for (std::size_t j = 0; j < v.size(); ++j) {
            const Vec3 a = v[j], b = v[(j+1)%v.size()], t = (b-a).normalized();
            const Vec3 inward = (centre-a-t.dot(centre-a)*t).normalized();
            node(a);
            raw.push_back({a,b,{{ids[i],inward}}});
        }
    }
    // Split at T junctions before classifying adjacency.
    std::map<std::pair<std::size_t,std::size_t>, std::vector<Side>> adjacency;
    for (const auto &segment : raw) {
        const auto &a = segment.start, &b = segment.end;
        const Vec3 t = (b-a).normalized();
        const double length = (b-a).norm();
        std::vector<std::pair<double,std::size_t>> nodes;
        const double ka = axis.dot(a), kb = axis.dot(b);
        for (auto it = ordered.lower_bound(std::min(ka, kb)-weld);
             it != ordered.end() && it->first <= std::max(ka, kb)+weld; ++it) {
            const Vec3 v = vertices[it->second]-a;
            const double s = t.dot(v);
            if (s >= -weld && s <= length+weld && (v-s*t).norm() <= weld)
                nodes.emplace_back(s,it->second);
        }
        std::sort(nodes.begin(), nodes.end());
        for (std::size_t j = 1; j < nodes.size(); ++j) {
            auto &sides = adjacency[std::minmax(nodes[j-1].second,nodes[j].second)];
            const auto &side = segment.sides.front();
            if (std::none_of(sides.begin(), sides.end(), [&](const Side &v) {
                return side.id == v.id && (side.inward-v.inward).norm() < weld;
            })) sides.push_back(side);
        }
    }
    std::vector<Wedge> edges;
    for (auto &[pair,sides] : adjacency) {
        if (sides.size() > 2) {
            warn(warnings, "Skipped a nonmanifold diffraction edge");
            continue;
        }
        if (sides.size() == 2 && sides[0].id == sides[1].id) continue;
        if (std::any_of(sides.begin(), sides.end(), [&](const Side &s) {
            return scene.materials()[s.id].kind != MaterialKind::PEC;
        })) {
            warn(warnings, "Skipped non-PEC edge diffraction");
            continue;
        }
        if (sides.size() == 2 && sides[0].id > sides[1].id) std::swap(sides[0],sides[1]);
        Wedge edge{vertices[pair.first],vertices[pair.second],sides[0].inward,2*pi,{sides[0].id}};
        if (sides.size() == 2) {
            const Vec3 &other = sides[1].inward;
            const Vec3 cross = edge.radial0.cross(other);
            if (cross.norm() < weld) continue;
            if ((edge.end-edge.start).dot(cross) > 0) std::swap(edge.start,edge.end);
            edge.exteriorAngle -= std::atan2(cross.norm(),edge.radial0.dot(other));
            edge.faces.push_back(sides[1].id);
        }
        for (auto it = edges.begin(); it != edges.end();) {
            if (join(edge,*it)) it = edges.erase(it);
            else ++it;
        }
        edges.push_back(edge);
    }
    return edges;
}

const std::vector<Wedge> &CompiledScene::edges(std::vector<std::string> *warnings) const {
    std::call_once(data_->edgeInit, [&] {
        data_->edges = build_edges(*this, &data_->edgeWarnings);
    });
    if (warnings)
        for (const auto &message : data_->edgeWarnings) warn(warnings, message);
    return data_->edges;
}

std::vector<Wedge> pec_edges(const CompiledScene &compiled, std::vector<std::string> *warnings) {
    return compiled.edges(warnings);
}

std::optional<DiffractionPath> stationary_edge_path(const Wedge &edge, const Vec3 &tx, const Vec3 &rx,
                                                   double tolerance) {
    const Vec3 t = (edge.end-edge.start).normalized();
    if (!tx.allFinite() || !rx.allFinite() || !edge.start.allFinite() || !edge.end.allFinite() ||
        !(tolerance >= 0 && std::isfinite(tolerance)) || (edge.end-edge.start).norm() <= tolerance ||
        !(edge.exteriorAngle > pi && edge.exteriorAngle <= 2*pi) ||
        !edge.radial0.allFinite() || std::abs(t.dot(edge.radial0)) > 1e-8 ||
        std::abs(edge.radial0.norm()-1) > 1e-8)
        throw std::invalid_argument("Invalid wedge geometry or endpoints");
    const Vec3 a = tx-edge.start, b = rx-edge.start;
    const double da = t.cross(a).norm(), db = t.cross(b).norm();
    if (std::min(da,db) <= tolerance) return {};
    // Unfold about the edge. The unique root of d(|Tx-D|+|D-Rx|)/ds = 0
    // divides the two axial projections in the ratio of their radial distances.
    const double s = (db*t.dot(a)+da*t.dot(b))/(da+db);
    if (s <= tolerance || s >= (edge.end-edge.start).norm()-tolerance) return {};
    const Vec3 point = edge.start+s*t;
    const double l1 = (tx-point).norm(), l2 = (rx-point).norm(), sinBeta = da/l1;
    if (sinBeta < 1e-8) return {};
    auto azimuth = [&](const Vec3 &v) {
        const double phi = std::atan2(t.cross(edge.radial0).dot(v),edge.radial0.dot(v));
        return phi < 0 ? phi+2*pi : phi;
    };
    const double phi1 = azimuth(a), phi2 = azimuth(b);
    if (phi1 > edge.exteriorAngle || phi2 > edge.exteriorAngle) return {};
    return DiffractionPath{tx,point,rx,t,l1,l2,phi1,phi2,sinBeta,edge};
}

// Negative-time convention. With z = exp(-i*pi/4)*sqrt(x), the transition
// function is sqrt(pi)*z*erfcx(z). Integrate the decaying contour with a
// fixed Gauss rule to avoid the cancellation in 1-erf(z).
Complex utd_transition(double x) {
    if (!std::isfinite(x) || x < 0) throw std::invalid_argument("UTD argument must be finite and nonnegative");
    if (x == 0) return 0;
    if (x >= 36) {
        Complex value = 1, term = 1;
        for (int j = 1; j <= 32; ++j) {
            term *= Complex(0,-(j-0.5)/x);
            value += term;
            if (std::abs(term) < 1e-16) break;
        }
        return value;
    }
    constexpr double nodes[] = {0.09501250983763744,0.2816035507792589,0.4580167776572274,
        0.6178762444026438,0.7554044083550030,0.8656312023878318,0.9445750230732326,0.9894009349916499};
    constexpr double weights[] = {0.1894506104550685,0.1826034150449236,0.16915651939500254,
        0.14959598881657673,0.12462897125553387,0.09515851168249278,0.06225352393864789,0.027152459411754095};
    const Complex z = Complex(1,-1)*std::sqrt(x/2);
    Complex sum = 0;
    for (int i = 0; i < 7; ++i)
        for (int j = 0; j < 8; ++j)
            for (double sign : {-1.,1.}) {
                const double u = i+0.5*(1+sign*nodes[j]);
                sum += weights[j]*std::exp(-u*(u+2.*z));
            }
    return z*sum;
}

DiffractionCoefficients pec_diffraction(double k, double reducedDistance, double sinBeta,
                                         double exteriorAngle, double phiIncident, double phiOutgoing) {
    if (!(k > 0 && reducedDistance > 0 && std::isfinite(k*reducedDistance) &&
          sinBeta > 0 && sinBeta <= 1+1e-12 && exteriorAngle > pi && exteriorAngle <= 2*pi &&
          phiIncident >= 0 && phiIncident <= exteriorAngle && phiOutgoing >= 0 && phiOutgoing <= exteriorAngle))
        throw std::invalid_argument("Invalid wave number, distance or exterior wedge angles");
    const double n = exteriorAngle/pi;
    const double kl = k*reducedDistance*sinBeta*sinBeta;
    // Kouyoumjian-Pathak PEC wedge. Reduce each cotangent to its nearest
    // pole and evaluate its product with the transition function as a unit.
    const auto term = [&](double a) -> Complex {
        const double r = std::remainder(a,2*exteriorAngle);
        if (std::abs(r) < 1e-13) {
            // A physical edge blocks the GO path exactly at the boundary.
            // The shadow-side limit supplies half the incident/image field.
            return -n*std::sqrt(2*pi*kl)*std::polar(1.,-pi/4);
        }
        const double s = std::sin(0.5*r);
        return utd_transition(2*kl*s*s)/std::tan(r/(2*n));
    };
    const double delta = phiOutgoing-phiIncident, sum = phiOutgoing+phiIncident;
    const Complex scale = -std::polar(1.,pi/4)/(2*n*std::sqrt(2*pi*k)*sinBeta);
    const Complex direct = scale*(term(pi+delta)+term(pi-delta));
    const Complex image = scale*(term(pi+sum)+term(pi-sum));
    return {direct-image,direct+image};
}

PathField diffracted_field(const DiffractionPath &p, const Vec3C &sourceRE, const FieldOptions &options,
                           const std::vector<Material> &materials) {
    const double a = p.incidentLength, b = p.outgoingLength;
    const Vec3 in = (p.point-(p.before ? p.before->position : p.tx)).normalized();
    const Vec3 out = ((p.after ? p.after->position : p.rx)-p.point).normalized();
    const Vec3 si = (p.tangent-p.tangent.dot(in)*in).normalized();
    const Vec3 so = (p.tangent-p.tangent.dot(out)*out).normalized();
    const double f = options.frequencyHz, n = options.background.index(f).real();
    const auto d = pec_diffraction(wavenumber(f)*n,a*b/(a+b),p.sinBeta,p.edge.exteriorAngle,
                                    p.phiIncident,p.phiOutgoing);
    PathField field;
    field.frequencyHz = f;
    field.arrivalDirection = p.after ? (p.rx-p.after->position).normalized() : out;
    field.pathLength = a+b;
    field.opticalPath = n*(a+b);
    field.delay = field.opticalPath/speedOfLight;
    field.fieldFactor = 1/std::sqrt(a*b*(a+b));
    const auto apply = [&](const Vec3C &e, const SequenceReflection &hit, const Vec3 &direction) -> Vec3C {
        const double cosine = std::min(1.,std::abs(direction.dot(hit.normal)));
        const auto r = fresnel(options.background,materials.at(hit.surfaceIndex),cosine,f);
        field.reflections.push_back({std::acos(cosine),r.rs,r.rp});
        return reflection_matrix(direction,hit.normal,r.rs,r.rp)*e;
    };
    const Vec3C incident = p.before ? apply(sourceRE,*p.before,(p.before->position-p.tx).normalized()) : sourceRE;
    field.transportedField = d.soft*si.cast<Complex>().dot(incident)*so.cast<Complex>() +
        d.hard*in.cross(si).cast<Complex>().dot(incident)*out.cross(so).cast<Complex>();
    if (p.after) field.transportedField = apply(field.transportedField,*p.after,out);
    field.field = field.transportedField*std::polar(field.fieldFactor, options.includePropagationPhase ?
                                                      2*pi*std::remainder(f*field.delay,1.) : 0.);
    field.normalizedField = field.field/options.sourceReference;
    return field;
}

void append_diffractions(SimulationResult &result, const CompiledScene &scene) {
    const auto &c = result.config;
    const Vec3 tx = result.transmitter.position, rx = result.receiver.position;
    // Only remove the geometric endpoints. A larger Newton self-hit
    // threshold must not hide unrelated blockers on either leg.
    constexpr double eps = weld;
    const double lambda = speedOfLight/(c.frequencyHz*c.background.index(c.frequencyHz).real());
    const auto clear = [&](const Vec3 &start, const Vec3 &end) {
        const Vec3 v = end-start;
        return v.norm() > eps && !scene.occluded(start,v.normalized(),eps,v.norm()-eps);
    };
    const auto try_path = [&](const Wedge &edge, std::optional<std::size_t> mirror, bool before) {
        Vec3 a = tx, b = rx;
        if (mirror) {
            const auto plane = *detail::plane_of(scene.scene().surfaces()[*mirror]);
            auto &source = before ? a : b;
            source -= 2*plane.normal.dot(source-plane.base)*plane.normal;
        }
        auto d = stationary_edge_path(edge,a,b,weld);
        if (!d || d->incidentLength+d->outgoingLength > c.maxDistance) return;
        if (mirror) {
            const auto &image = before ? a : b;
            const auto &port = before ? tx : rx;
            const Vec3 v = image-d->point;
            const auto hit = scene.closest_hit(d->point,v.normalized(),eps,v.norm()-eps);
            if (!hit || hit->ambiguous || scene.patch_ids()[hit->surfaceIndex] != *mirror) return;
            const Vec3 point = d->point+hit->distance*v.normalized();
            if (scene.on_boundary(hit->surfaceIndex,point) || !clear(port,point)) return;
            auto &reflection = before ? d->before : d->after;
            reflection = SequenceReflection{hit->surfaceIndex,point,hit->normal,
                                              before ? (point-port).norm() : hit->distance,*mirror};
        }
        d->tx = tx;
        d->rx = rx;
        if ((!d->before && !clear(tx,d->point)) || (!d->after && !clear(rx,d->point))) return;
        const Vec3 in = ((d->before ? d->before->position : d->point)-tx).normalized();
        const double fresnelRadius = std::sqrt(lambda*d->incidentLength*d->outgoingLength/
                                               (d->incidentLength+d->outgoingLength))/d->sinBeta;
        if (std::min((d->point-edge.start).norm(),(d->point-edge.end).norm()) < fresnelRadius)
            warn(&result.warnings,"Stationary point within one Fresnel radius of a wedge endpoint");
        if (std::min(d->incidentLength,d->outgoingLength) < 10*lambda || d->sinBeta < 0.05)
            warn(&result.warnings,"Short leg or nearly axial incidence outside the usual UTD regime");
        Path path;
        path.diffraction = *d;
        path.candidate = std::numeric_limits<std::size_t>::max();
        path.refinement.transmitterPosition = tx;
        path.refinement.receiverPosition = rx;
        path.refinement.launchDirection = in;
        path.sourceField = result.transmitter.antenna.farfield(in,c.frequencyHz,c.background);
        path.field = diffracted_field(*d,path.sourceField,{c.frequencyHz,c.background,c.sourceReference},
                                      scene.scene().materials());
        result.paths.push_back(std::move(path));
    };
    for (const Wedge &edge : scene.edges(&result.warnings)) {
        try_path(edge,{},false);
        if (c.mixedDiffraction && c.maxReflections > 0) {
            for (const auto patch : scene.planar_patches()) {
                if (std::find(edge.faces.begin(),edge.faces.end(),patch) != edge.faces.end()) continue;
                try_path(edge,patch,true);
                try_path(edge,patch,false);
            }
        }
    }
}
} // namespace rt
