#include <raytracing/antenna.hpp>
#include "quadrature.hpp"
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <functional>
#include <fstream>
#include <map>
#include <mutex>
#include <sstream>
#include <stdexcept>

namespace rt {
    namespace {
        using Pattern = std::shared_ptr<const FarfieldPattern>;

        template<class... Ts>
        struct overloaded : Ts... {
            using Ts::operator()...;
        };

        bool positive(double x) { return std::isfinite(x) && x > 0; }
        bool nonzero(Complex x) { return std::isfinite(x.real()) && std::isfinite(x.imag()) && std::abs(x) > 0; }

        void require(bool condition, const char *message) {
            if (!condition) throw std::invalid_argument(message);
        }

        // Whitespace/comma separated tokens with // comments.
        struct Reader {
            std::ifstream input;
            std::istringstream row;
            std::uintmax_t bytes;

            explicit Reader(const std::filesystem::path &p) : input(p) {
                if (!input) throw std::runtime_error("Cannot open farfield file: " + p.string());
                bytes = std::filesystem::file_size(p);
            }

            std::string token() {
                std::string value, line;
                while (!(row >> value)) {
                    if (!std::getline(input, line)) throw std::runtime_error("Truncated farfield file");
                    if (const auto comment = line.find("//"); comment != std::string::npos) line.resize(comment);
                    std::replace_if(line.begin(), line.end(), [](char c) { return c == ',' || c == ';'; }, ' ');
                    row.clear();
                    row.str(line);
                }
                return value;
            }

            static double parse(const std::string &value) {
                std::size_t used;
                const double result = std::stod(value, &used);
                require(used == value.size() && std::isfinite(result), "Invalid farfield number");
                return result;
            }
            double number() { return parse(token()); }
            std::size_t count() {
                const double value = number();
                require(value >= 1 && value <= bytes && value == std::floor(value), "Invalid farfield count");
                return static_cast<std::size_t>(value);
            }
            void grid(std::size_t nf, std::size_t nt, std::size_t np) const {
                // Even the shortest possible text sample requires at least four bytes.
                require(nt >= 2 && np >= 2 && nf <= bytes / 4 / nt / np, "Invalid farfield grid dimensions");
            }
            Vec3 vec() {
                const double x = number(), y = number(), z = number();
                return {x, y, z};
            }
        };

        std::string lower(std::string text) {
            std::transform(text.begin(), text.end(), text.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            return text;
        }

        Vec3 theta_hat(double theta, double phi) {
            return {std::cos(theta) * std::cos(phi), std::cos(theta) * std::sin(phi), -std::sin(theta)};
        }

        Vec3 phi_hat(double phi) { return {-std::sin(phi), std::cos(phi), 0}; }

        struct Interval {
            std::size_t a, b;
            double weight;
        };

        Interval bracket(const std::vector<double> &axis, double value) {
            require(!axis.empty() && std::isfinite(value), "Missing farfield axis or nonfinite coordinate");
            const double tolerance = 1e-10 * std::max({1.0, std::abs(axis.front()), std::abs(axis.back())});
            if (value < axis.front() - tolerance || value > axis.back() + tolerance)
                throw std::out_of_range("Requested direction/frequency is outside farfield coverage");
            value = std::clamp(value, axis.front(), axis.back());
            const auto upper = std::upper_bound(axis.begin(), axis.end(), value);
            if (upper == axis.end()) return {axis.size() - 1, axis.size() - 1, 0};
            if (upper == axis.begin()) return {0, 0, 0};
            const auto b = static_cast<std::size_t>(upper - axis.begin()), a = b - 1;
            return {a, b, (value - axis[a]) / (axis[b] - axis[a])};
        }

        Interval phi_bracket(const FarfieldPattern &p, double phi) {
            const auto &axis = p.phiDegrees;
            require(axis.size() >= 2, "A farfield grid needs at least two azimuths");
            phi = std::fmod(phi - axis.front() + 720.0, 360.0) + axis.front();
            if (phi <= axis.back()) return bracket(axis, phi);
            const double wrap = axis.front() + 360;
            if (wrap - axis.back() > 1.01 * (axis.back() - axis[axis.size() - 2]))
                throw std::out_of_range("Requested azimuth outside farfield coverage");
            return {axis.size() - 1, 0, (phi - axis.back()) / (wrap - axis.back())};
        }

        Interval frequency_bracket(const FarfieldPattern &p, double f) {
            return p.frequencyIndependent ? Interval{0, 0, 0} : bracket(p.frequenciesHz, f);
        }

        Vec3C interpolate(const FarfieldPattern &p, const Vec3 &d, double f) {
            const double theta = std::atan2(std::hypot(d.x(), d.y()), d.z()) * 180 / pi;
            const double phi = std::atan2(d.y(), d.x()) * 180 / pi;
            const auto ti = bracket(p.thetaDegrees, theta), pi_ = phi_bracket(p, phi), fi = frequency_bracket(p, f);
            const auto angular = [&](std::size_t frequency) -> Vec3C {
                const auto at = [&](std::size_t ph, std::size_t th) -> const Vec3C & {
                    return p.coefficients.at((frequency * p.phiDegrees.size() + ph) * p.thetaDegrees.size() + th);
                };
                const Vec3C a = (1 - ti.weight) * at(pi_.a, ti.a) + ti.weight * at(pi_.a, ti.b);
                const Vec3C b = (1 - ti.weight) * at(pi_.b, ti.a) + ti.weight * at(pi_.b, ti.b);
                return (1 - pi_.weight) * a + pi_.weight * b;
            };
            const Vec3C value = (1 - fi.weight) * angular(fi.a) + fi.weight * angular(fi.b);
            const Vec3C dc = d.cast<Complex>();
            return value - dc.dot(value) * dc; // keep transverse after Cartesian interpolation
        }

        double sinc(double x) { return std::abs(x) < 1e-8 ? 1 - x * x / 6 : std::sin(x) / x; }

        // Only thin wires and apertures require angular quadrature. The key contains
        // every scalar that enters the integral. Rotating the pattern or changing
        // its global phase leaves total power unchanged.
        using PowerKey = std::array<double, 6>; // k, eta, length/width, height (0 = wire), |Ix|², |Iy|²

        double integrated_power(const PowerKey &key, std::size_t order) {
            const auto [k, eta, width, height, ex2, ey2] = key;
            const auto [nodes, weights] = detail::gauss_legendre(order);
            double power = 0;
            if (height == 0) {
                // A wire is axisymmetric and symmetric across the equator.
                const double half = k * width / 2;
                for (std::size_t i = 0; i < order; ++i) {
                    const double z = (nodes[i] + 1) / 2;
                    const double shape = (std::cos(half * z) - std::cos(half)) /
                                         (std::sqrt(1 - z * z) * std::sin(half));
                    power += weights[i] * shape * shape;
                }
                return power * eta * ex2 / (4 * pi);
            }
            // Aperture: front hemisphere only. Summing four quadrants cancels
            // the xy cross term exactly, including for elliptical polarization.
            std::vector<double> cx(order), cy(order);
            for (std::size_t j = 0; j < order; ++j) {
                const double phi = pi * (j + 0.5) / (2 * order);
                cx[j] = std::cos(phi);
                cy[j] = std::sin(phi);
            }
            for (std::size_t i = 0; i < order; ++i) {
                const double z = (nodes[i] + 1) / 2, rho = std::sqrt(1 - z * z);
                double ring = 0;
                for (std::size_t j = 0; j < order; ++j) {
                    const double x = rho * cx[j], y = rho * cy[j];
                    const double shape = sinc(k * width * x / 2) * sinc(k * height * y / 2);
                    ring += shape * shape * (ex2 * (x * x + z * z) + ey2 * (y * y + z * z));
                }
                power += weights[i] * ring;
            }
            const double scale = k * width * height / (2 * pi);
            return power * scale * scale * pi / (2 * eta * order);
        }

        double cached_power(const PowerKey &key) {
            static std::map<PowerKey, double> cache;
            static std::mutex mutex;
            require(std::all_of(key.begin(), key.end(), [](double v) { return std::isfinite(v); }),
                    "Nonfinite antenna power parameter");
            {
                std::scoped_lock lock(mutex);
                if (const auto hit = cache.find(key); hit != cache.end()) return hit->second;
            }
            const double wavelengths = key[0] * std::max(key[2], key[3]) / (2 * pi);
            constexpr std::size_t limit = 4096;
            if (wavelengths > limit / 4) throw std::out_of_range("Antenna exceeds power quadrature resolution");
            std::size_t order = std::max<std::size_t>(16, static_cast<std::size_t>(std::ceil(2 * wavelengths)));
            double previous = integrated_power(key, order);
            // Integrate outside the lock so independent links can run concurrently.
            while (order < limit) {
                order = std::min(2 * order, limit);
                const double power = integrated_power(key, order);
                if (positive(power) && std::abs(power - previous) <= 1e-7 * power) {
                    std::scoped_lock lock(mutex);
                    if (cache.size() >= 4096) cache.erase(cache.begin());
                    cache.emplace(key, power);
                    return power;
                }
                previous = power;
            }
            throw std::runtime_error("Antenna power quadrature did not converge");
        }

        Vec3C isotropic_vector(const Vec3 &d, Polarization polarization) {
            // Retain small transverse components when d.z() rounds to +/-1.
            const double theta = std::atan2(std::hypot(d.x(), d.y()), d.z()),
                         phi = std::atan2(d.y(), d.x());
            const Vec3C et = theta_hat(theta, phi).cast<Complex>(), ep = phi_hat(phi).cast<Complex>();
            switch (polarization) {
                case Polarization::Vertical: return et;
                case Polarization::Horizontal: return ep;
                case Polarization::RightCircular: return (et + Complex(0, 1) * ep) / std::sqrt(2.0);
                case Polarization::LeftCircular: return (et - Complex(0, 1) * ep) / std::sqrt(2.0);
            }
            return et;
        }
    } // namespace

    Antenna &Antenna::rotate(const Vec3 &worldAxis, double angleDegrees) {
        require(worldAxis.allFinite() && worldAxis.norm() > 0 && std::isfinite(angleDegrees),
                "Antenna rotation needs a finite nonzero axis and finite angle");
        orientation = Eigen::AngleAxisd(angleDegrees * pi / 180.0, worldAxis.normalized()).toRotationMatrix() *
                      orientation;
        return *this;
    }

    void Antenna::validate(double f, const Material &medium) const {
        require(positive(f) && std::isfinite(receiveCalibration.real()) && std::isfinite(receiveCalibration.imag()),
                "Antenna frequency must be positive and calibration finite");
        require((orientation.transpose() * orientation - Eigen::Matrix3d::Identity()).norm() <= 1e-10 &&
                std::abs(orientation.determinant() - 1) <= 1e-10, "Antenna orientation must be a rotation matrix");
        const double k = wavenumber(f) * medium.index(f).real();
        std::visit(overloaded{
                       [](const Isotropic &m) { require(nonzero(m.amplitude), "Isotropic amplitude must be nonzero"); },
                       [](const ShortDipole &m) {
                           require(positive(m.effectiveLength) && nonzero(m.current),
                                   "Short dipole needs a positive length and nonzero current");
                       },
                       [k](const ThinWireDipole &m) {
                           require(positive(m.length) && nonzero(m.feedCurrent) &&
                                   std::abs(std::sin(k * m.length / 2)) >= 1e-8,
                                   "Thin-wire dipole needs a positive length, nonzero current and no feed current node");
                       },
                       [](const RectangularAperture &m) {
                           require(positive(m.width) && positive(m.height) &&
                                   positive(std::abs(m.fieldX) + std::abs(m.fieldY)),
                                   "Aperture needs positive dimensions and a nonzero field");
                       },
                       [f](const Pattern &p) {
                           require(p != nullptr && p->thetaDegrees.size() >= 2 && p->phiDegrees.size() >= 2 &&
                                   !p->frequenciesHz.empty(), "Imported antenna has no usable grid");
                           if (!p->frequencyIndependent) bracket(p->frequenciesHz, f);
                       },
                   }, model);
    }

    Vec3C Antenna::farfield(const Vec3 &world, double f, const Material &medium) const {
        require(std::abs(world.squaredNorm() - 1.0) < 1e-8, "Antenna direction must be a unit vector");
        const Vec3 d = orientation.transpose() * world;
        const double k = wavenumber(f) * medium.index(f).real();
        const double eta = medium.impedance(f).real();
        const Vec3 transverse = Vec3::UnitZ() - d.z() * d;
        const Vec3C local = std::visit(overloaded{
                                           [&](const Isotropic &m) -> Vec3C {
                                               return m.amplitude * isotropic_vector(d, m.polarization);
                                           },
                                           [&](const ShortDipole &m) -> Vec3C {
                                               return Complex(0, eta * k * m.effectiveLength / (4 * pi)) * m.current *
                                                      transverse.cast<Complex>();
                                           },
                                           [&](const ThinWireDipole &m) -> Vec3C {
                                               const double s = transverse.norm(), half = k * m.length / 2;
                                               if (s <= 1e-10) return Vec3C::Zero();
                                               const double shape = (std::cos(half * d.z()) - std::cos(half)) /
                                                                    (s * std::sin(half));
                                               return Complex(0, eta / (2 * pi)) * m.feedCurrent * shape *
                                                      (transverse / s).cast<Complex>();
                                           },
                                           [&](const RectangularAperture &m) -> Vec3C {
                                               if (d.z() <= 0) return Vec3C::Zero();
                                               const Vec3C e(m.fieldX, m.fieldY, 0);
                                               const Vec3C dc = d.cast<Complex>(), z = Vec3C::UnitZ();
                                               return Complex(0, -k * m.width * m.height / (2 * pi)) *
                                                      sinc(k * m.width * d.x() / 2) * sinc(k * m.height * d.y() / 2) *
                                                      dc.cross(z.cross(e));
                                           },
                                           [&](const Pattern &p) -> Vec3C {
                                               require(p != nullptr, "Imported antenna has no pattern");
                                               return interpolate(*p, d, f);
                                           },
                                       }, model);
        return orientation.cast<Complex>() * local;
    }

    double Antenna::reference_power(double f, const Material &medium) const {
        const double eta = medium.impedance(f).real();
        if (const auto *pattern = std::get_if<Pattern>(&model)) {
            require(*pattern != nullptr, "Imported antenna has no pattern");
            const auto &p = **pattern;
            const auto &powers = receivePowerReference == PowerReference::Accepted ? p.acceptedPower
                                 : receivePowerReference == PowerReference::Radiated ? p.radiatedPower
                                 : p.stimulatedPower;
            const auto fi = frequency_bracket(p, f);
            const double power = (1 - fi.weight) * powers.at(fi.a) + fi.weight * powers.at(fi.b);
            require(positive(power), "Receiving with an imported pattern needs a positive power reference");
            return power;
        }
        if (const auto *m = std::get_if<Isotropic>(&model)) return 4 * pi * std::norm(m->amplitude) / (2 * eta);
        if (const auto *m = std::get_if<ShortDipole>(&model)) {
            const double k = wavenumber(f) * medium.index(f).real();
            return eta * k * k * m->effectiveLength * m->effectiveLength * std::norm(m->current) / (12 * pi);
        }
        validate(f, medium);
        const double k = wavenumber(f) * medium.index(f).real();
        if (const auto *wire = std::get_if<ThinWireDipole>(&model))
            return cached_power({k, eta, wire->length, 0, std::norm(wire->feedCurrent), 0});
        const auto &aperture = std::get<RectangularAperture>(model);
        return cached_power({k, eta, aperture.width, aperture.height,
                             std::norm(aperture.fieldX), std::norm(aperture.fieldY)});
    }

    Complex Antenna::receive(const Vec3 &look, const Vec3C &field, double f, const Material &medium) const {
        require(std::abs(look.squaredNorm() - 1.0) < 1e-8 && field.allFinite(),
                "Antenna receive needs a unit look direction and finite incident field");
        Vec3C weight;
        if (const auto *m = std::get_if<Isotropic>(&model)) {
            require(nonzero(m->amplitude) && positive(f), "Isotropic receive needs an amplitude and frequency");
            // Normalize magnitude only. As for the other reciprocal patterns,
            // a complex phase reference must survive swapping Tx and Rx.
            weight = (m->amplitude / std::abs(m->amplitude)) *
                     (orientation.cast<Complex>() * isotropic_vector(orientation.transpose() * look, m->polarization));
        } else
            weight = farfield(look, f, medium) *
                     std::sqrt(4 * pi / (2 * medium.impedance(f).real() * reference_power(f, medium)));
        return receiveCalibration * (weight.transpose() * field).value();
    }

    Antenna load_farfield(const std::filesystem::path &path, const FarfieldImportOptions &options) {
        require(std::isfinite(options.scale) && options.scale != 0 &&
                std::isfinite(options.inputPower) && options.inputPower >= 0,
                "Farfield scale must be finite and nonzero and input power finite and nonnegative");
        Reader r(path);
        auto p = std::make_shared<FarfieldPattern>();
        p->source = path.filename().string();
        const auto convert = [&](double theta, double phi, Complex et, Complex ep) -> Vec3C {
            const double t = theta * pi / 180, ph = phi * pi / 180;
            Vec3C value = (et * theta_hat(t, ph).cast<Complex>() + ep * phi_hat(ph).cast<Complex>()) * options.scale;
            return options.convention == PhasorConvention::PositiveTime ? value.conjugate() : value;
        };
        const auto extension = lower(path.extension().string());
        if (extension == ".ffs") {
            if (r.number() != 3.0 || r.token() != "Farfield")
                throw std::runtime_error("Only CST Farfield Source version 3.0 is supported");
            const auto nf = r.count();
            p->exportPosition = r.vec();
            const Vec3 z = r.vec(), x = r.vec();
            p->exportOrientation << x, z.cross(x), z;
            for (std::size_t i = 0; i < nf; ++i) {
                p->radiatedPower.push_back(r.number());
                p->acceptedPower.push_back(r.number());
                p->stimulatedPower.push_back(r.number());
                p->frequenciesHz.push_back(r.number());
            }
            for (std::size_t f = 0; f < nf; ++f) {
                const auto np = r.count(), nt = r.count();
                r.grid(nf, nt, np);
                if (f == 0) {
                    p->thetaDegrees.resize(nt);
                    p->phiDegrees.resize(np);
                    p->coefficients.reserve(nf * np * nt);
                } else if (np != p->phiDegrees.size() || nt != p->thetaDegrees.size())
                    throw std::runtime_error("CST frequency blocks use different angular grids");
                for (std::size_t ph = 0; ph < np; ++ph)
                    for (std::size_t th = 0; th < nt; ++th) {
                        const double phi = r.number(), theta = r.number();
                        const double tr = r.number(), ti = r.number(), pr = r.number(), pi_ = r.number();
                        if (f == 0 && ph == 0) p->thetaDegrees[th] = theta;
                        if (f == 0 && th == 0) p->phiDegrees[ph] = phi;
                        require(p->thetaDegrees[th] == theta && p->phiDegrees[ph] == phi,
                                "CST rows must use the same angular grid at each frequency");
                        p->coefficients.push_back(convert(theta, phi, {tr, ti}, {pr, pi_}));
                    }
            }
        } else if (extension == ".ffd") {
            const double ts = r.number(), te = r.number();
            const auto nt = r.count();
            const double ps = r.number(), pe = r.number();
            const auto np = r.count();
            r.grid(1, nt, np);
            for (std::size_t t = 0; t < nt; ++t) p->thetaDegrees.push_back(ts + (te - ts) * t / (nt - 1));
            for (std::size_t ph = 0; ph < np; ++ph) p->phiDegrees.push_back(ps + (pe - ps) * ph / (np - 1));
            // Either a "Frequencies n" header with Frequency blocks, or one frequency-independent block.
            auto next = r.token();
            std::size_t nf = 1;
            if (lower(next) == "frequencies") nf = r.count();
            else p->frequencyIndependent = true;
            r.grid(nf, nt, np);
            p->coefficients.resize(nf * nt * np);
            for (std::size_t f = 0; f < nf; ++f) {
                if (p->frequencyIndependent) p->frequenciesHz.push_back(0);
                else {
                    if (lower(r.token()) != "frequency") throw std::runtime_error("Expected an HFSS Frequency block");
                    p->frequenciesHz.push_back(r.number());
                }
                for (std::size_t th = 0; th < nt; ++th)
                    for (std::size_t ph = 0; ph < np; ++ph) {
                        const double tr = p->frequencyIndependent && th == 0 && ph == 0 ? Reader::parse(next) : r.number();
                        const double ti = r.number(), pr = r.number(), pi_ = r.number();
                        p->coefficients[(f * np + ph) * nt + th] =
                                convert(p->thetaDegrees[th], p->phiDegrees[ph], {tr, ti}, {pr, pi_});
                    }
                p->acceptedPower.push_back(options.inputPower);
                p->radiatedPower.push_back(0);
                p->stimulatedPower.push_back(options.inputPower);
            }
        } else
            throw std::invalid_argument("Expected a CST .ffs or HFSS .ffd file");
        const auto increasing = [](const std::vector<double> &axis) {
            return std::adjacent_find(axis.begin(), axis.end(), std::greater_equal<>()) == axis.end();
        };
        require(increasing(p->thetaDegrees) && p->thetaDegrees.front() >= 0 && p->thetaDegrees.back() <= 180 &&
                increasing(p->phiDegrees) && p->phiDegrees.back() - p->phiDegrees.front() <= 360 &&
                increasing(p->frequenciesHz) && (p->frequencyIndependent || positive(p->frequenciesHz.front())),
                "Expected increasing farfield axes, theta in [0,180] and at most one azimuth revolution");
        require(std::all_of(p->coefficients.begin(), p->coefficients.end(), [](const auto &v) { return v.allFinite(); }),
                "Nonfinite farfield coefficient");
        Antenna antenna{Pattern(p)};
        antenna.receivePowerReference = options.receivePowerReference;
        if (options.useExportAxes) antenna.orientation = p->exportOrientation;
        antenna.validate(p->frequencyIndependent ? 1.0 : p->frequenciesHz.front());
        return antenna;
    }
} // namespace rt
