#include <raytracing/material.hpp>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace rt {
    Material Material::dielectric(Complex epsilon, double conductivity, double mu, std::string name) {
        return {MaterialKind::Dielectric, epsilon, mu, conductivity, std::move(name)};
    }

    Material Material::conductor(double conductivity, double mu, std::string name) {
        return {MaterialKind::Conductor, 1.0, mu, conductivity, std::move(name)};
    }

    Material Material::pec(std::string name) {
        return {MaterialKind::PEC, 1.0, 1.0, 0.0, std::move(name)};
    }

    Material Material::tabulated(std::vector<double> frequencies, std::vector<Complex> samples,
                                 double conductivity, double mu, std::string name) {
        Material result = dielectric(samples.empty() ? 1.0 : samples.front(), conductivity, mu, std::move(name));
        result.frequenciesHz = std::move(frequencies);
        result.epsilonSamples = std::move(samples);
        if (result.frequenciesHz.size() < 2)
            throw std::invalid_argument("A permittivity table needs at least two frequencies");
        result.validate();
        return result;
    }

    bool Material::equivalent(const Material &other) const {
        return kind == other.kind && epsilon == other.epsilon && mu == other.mu &&
               conductivity == other.conductivity && frequenciesHz == other.frequenciesHz &&
               epsilonSamples == other.epsilonSamples;
    }

    void Material::validate() const {
        if (kind == MaterialKind::PEC) return;
        if (!(std::isfinite(epsilon.real()) && std::isfinite(epsilon.imag()) && epsilon.real() > 0 &&
              epsilon.imag() >= 0 && std::isfinite(mu) && mu > 0 && std::isfinite(conductivity) && conductivity >= 0))
            throw std::invalid_argument("Material '" + name + "' must be passive: Re(epsilon) > 0, Im(epsilon) >= 0, "
                                        "mu > 0, conductivity >= 0");
        if (kind == MaterialKind::Conductor && conductivity <= 0)
            throw std::invalid_argument("Conductor '" + name + "' needs a positive conductivity");
        if (frequenciesHz.size() != epsilonSamples.size() || frequenciesHz.size() == 1)
            throw std::invalid_argument("Invalid permittivity table dimensions");
        double previous = 0;
        for (std::size_t i = 0; i < frequenciesHz.size(); ++i) {
            const Complex e = epsilonSamples[i];
            if (!(std::isfinite(frequenciesHz[i]) && frequenciesHz[i] > previous &&
                  std::isfinite(e.real()) && e.real() > 0 && std::isfinite(e.imag()) && e.imag() >= 0))
                throw std::invalid_argument("Permittivity samples must be passive at increasing positive frequencies");
            previous = frequenciesHz[i];
        }
    }

    Complex Material::permittivity(double frequencyHz) const {
        if (!(std::isfinite(frequencyHz) && frequencyHz > 0) || kind == MaterialKind::PEC)
            throw std::invalid_argument("Permittivity requires a positive frequency and a non-PEC medium");
        Complex value = epsilon;
        if (!frequenciesHz.empty()) {
            if (frequencyHz < frequenciesHz.front() || frequencyHz > frequenciesHz.back())
                throw std::out_of_range("Requested frequency outside permittivity table");
            const auto upper = std::lower_bound(frequenciesHz.begin(), frequenciesHz.end(), frequencyHz);
            const auto i = static_cast<std::size_t>(upper - frequenciesHz.begin());
            value = epsilonSamples.at(i);
            if (i && *upper != frequencyHz) {
                const double fraction = (frequencyHz - frequenciesHz[i - 1]) / (*upper - frequenciesHz[i - 1]);
                value = epsilonSamples[i - 1] + fraction * (value - epsilonSamples[i - 1]);
            }
        }
        return value + Complex(0, conductivity / (2 * pi * frequencyHz * vacuumPermittivity));
    }

    Complex Material::index(double frequencyHz) const { return std::sqrt(permittivity(frequencyHz) * mu); }

    Complex Material::impedance(double frequencyHz) const {
        return freeSpaceImpedance * std::sqrt(mu / permittivity(frequencyHz));
    }

    Fresnel fresnel(const Material &incident, const Material &outgoing, double c, double frequencyHz) {
        if (!(c >= 0 && c <= 1 && frequencyHz > 0 && std::isfinite(frequencyHz)))
            throw std::invalid_argument("Fresnel requires a cosine in [0,1] and a positive frequency");
        incident.validate();
        outgoing.validate();
        const Complex q1 = incident.index(frequencyHz) * c;
        const Complex tangent2 = incident.permittivity(frequencyHz) * incident.mu * (1.0 - c * c);
        const Complex q2 = outgoing.kind == MaterialKind::PEC ? 0.0 : normal_wavenumber(outgoing, tangent2, frequencyHz);
        return fresnel_normal(incident, outgoing, q1, q2, frequencyHz);
    }

    Complex normal_wavenumber(const Material &medium, Complex tangentSquared, double frequencyHz) {
        const Complex square = medium.permittivity(frequencyHz) * medium.mu - tangentSquared;
        Complex q = std::sqrt(square);
        // Forward phase for propagating waves, decay for evanescent waves. A complex
        // tangential component can give negative Im(q) at a lossy-to-clear interface.
        if (square.real() < 0 && q.imag() < 0) q = -q;
        return q;
    }

    Fresnel fresnel_normal(const Material &incident, const Material &outgoing, Complex q1, Complex q2,
                           double frequencyHz) {
        if (outgoing.kind == MaterialKind::PEC) return {-1.0, 1.0, 0.0, 0.0};
        const Complex e1 = incident.permittivity(frequencyHz), e2 = outgoing.permittivity(frequencyHz);
        const Complex n1 = std::sqrt(e1 * incident.mu), n2 = std::sqrt(e2 * outgoing.mu);
        // Equal index at exact grazing uses the continuous angular limit.
        if (q1 == Complex{} && q2 == Complex{}) q1 = q2 = 1;
        const auto ratio = [](Complex a, Complex b) { return std::abs(a + b) > 0 ? (a - b) / (a + b) : Complex(0); };
        const Complex rs = ratio(outgoing.mu * q1, incident.mu * q2), rp = ratio(e2 * q1, e1 * q2);
        if (outgoing.kind == MaterialKind::Conductor) return {rs, rp, 0.0, 0.0};
        return {rs, rp, 1.0 + rs, (outgoing.mu * n1) / (incident.mu * n2) * (1.0 + rp)};
    }

    Eigen::Matrix3cd reflection_matrix(const Vec3 &incidentDirection, const Vec3 &unitNormal, Complex rs, Complex rp) {
        const Vec3 reflected = incidentDirection - 2.0 * incidentDirection.dot(unitNormal) * unitNormal;
        Vec3 s = incidentDirection.cross(unitNormal);
        // At normal incidence rp = -rs, so any perpendicular s gives the same dyadic.
        s = s.norm() > 1e-12 ? s.normalized() : unitNormal.unitOrthogonal();
        const Vec3 pIncident = s.cross(incidentDirection), pReflected = s.cross(reflected);
        return rs * (s * s.transpose()).cast<Complex>() + rp * (pReflected * pIncident.transpose()).cast<Complex>();
    }
} // namespace rt
