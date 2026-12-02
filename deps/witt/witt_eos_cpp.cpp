#include <algorithm>
#include <atomic>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

constexpr double BK = 1.3806488E-16;
constexpr double HH = 6.62606957E-27;
constexpr double CC = 2.99792458E10;
constexpr double AMU = 1.660538921E-24;
constexpr double EV = 1.602176565E-12;
constexpr double ME = 9.10938188E-28;
constexpr double PI = 3.14159265358979323846;
const double SAHA_FAC = std::pow((2.0*PI*ME*BK)/(HH*HH),1.5);
constexpr int NCONTR = 28;
constexpr double PREC = 1.0e-5;
constexpr int MAX_ION_STAGES = 8;

const std::array<double, 99> ABUND_RAW = {{
    -0.04048,-1.07,-10.95,-10.89,-9.44,-3.48,-3.99,-3.11,-7.48,-3.95,
    -5.71,-4.46,-5.57,-4.49,-6.59,-4.83,-6.54,-5.48,-6.82,-5.68,
    -8.94,-7.05,-8.04,-6.37,-6.65,-4.50,-7.12,-5.79,-7.83,-7.44,
    -9.16,-8.63,-9.67,-8.69,-9.41,-8.81,-9.44,-9.14,-9.80,-9.54,
    -10.62,-10.12,-20.00,-10.20,-10.92,-10.35,-11.10,-10.18,-10.58,
    -10.04,-11.04,-9.80,-10.53,-9.81,-10.92,-9.91,-10.82,-10.49,
    -11.33,-10.54,-20.00,-11.04,-11.53,-10.92,-11.94,-10.94,-11.78,
    -11.11,-12.04,-10.96,-11.28,-11.16,-11.91,-10.93,-11.77,-10.59,
    -10.69,-10.24,-11.03,-10.95,-11.14,-10.19,-11.33,-20.00,-20.00,
    -20.00,-20.00,-20.00,-20.00,-11.92,-20.00,-12.51,-20.00,-20.00,
    -20.00,-20.00,-20.00,-20.00,-20.00
}};

const std::array<double, 99> AMASS = {{
    1.008,4.003,6.941,9.012,10.811,12.011,14.007,15.999,18.998,20.179,
    22.990,24.305,26.982,28.086,30.974,32.060,35.453,39.948,39.102,
    40.080,44.956,47.900,50.941,51.996,54.938,55.847,58.933,58.710,
    63.546,65.370,69.720,72.590,74.922,78.960,79.904,83.800,85.468,
    87.620,88.906,91.220,92.906,95.940,98.906,101.070,102.905,106.400,
    107.868,112.400,114.820,118.690,121.750,127.600,126.905,131.300,
    132.905,137.340,138.906,140.120,140.908,144.240,146.000,150.400,
    151.960,157.250,158.925,162.500,164.930,167.260,168.934,170.040,
    174.970,178.490,180.948,183.850,186.200,190.200,192.200,195.090,
    196.967,200.590,204.370,207.190,208.981,210.000,210.000,222.000,
    223.000,226.025,227.000,232.038,230.040,238.029,237.048,242.000,
    242.000,245.000,248.000,252.000,253.000
}};

uint32_t read_u32_be(std::ifstream& in) {
    unsigned char b[4];
    in.read(reinterpret_cast<char*>(b), 4);
    if (!in) throw std::runtime_error("Unexpected EOF while reading uint32");
    return (uint32_t(b[0]) << 24) | (uint32_t(b[1]) << 16) |
           (uint32_t(b[2]) << 8) | uint32_t(b[3]);
}

double read_f64_be(std::ifstream& in) {
    unsigned char b[8];
    in.read(reinterpret_cast<char*>(b), 8);
    if (!in) throw std::runtime_error("Unexpected EOF while reading double");
    uint64_t u = (uint64_t(b[0]) << 56) | (uint64_t(b[1]) << 48) |
                 (uint64_t(b[2]) << 40) | (uint64_t(b[3]) << 32) |
                 (uint64_t(b[4]) << 24) | (uint64_t(b[5]) << 16) |
                 (uint64_t(b[6]) << 8) | uint64_t(b[7]);
    double d;
    std::memcpy(&d, &u, sizeof(double));
    return d;
}

struct Element {
    uint32_t nstage = 0;
    uint32_t npf = 0;
    std::vector<double> pf;
    std::vector<double> eion;
};

struct GasResult {
    double pg;
    double fe;
    double f1;
    double f2;
    double f3;
    double phtot;
};

class WittEOS {
public:
    explicit WittEOS(const char* pf_path) {
        for (size_t i = 0; i < ABUND.size(); ++i) ABUND[i] = std::pow(10.0, ABUND_RAW[i]);
        double abtot = 0.0;
        for (double v : ABUND) abtot += v;
        for (double& v : ABUND) v /= abtot;
        ab_others = 0.0;
        for (size_t i = 1; i < ABUND.size(); ++i) ab_others += ABUND[i];
        ab_others /= ABUND[0];

        avw = 0.0;
        for (size_t i = 0; i < ABUND.size(); ++i) avw += ABUND[i] * AMASS[i];
        const double muH = avw / AMASS[0] / ABUND[0];
        rho_from_H = muH * AMASS[0] * AMU / BK;
        avw *= AMU;

        init_pf_data(pf_path);
    }

    double ne_from_rho_m3(double temp, double rho_kg_m3) const {
        const double rho_cgs = rho_kg_m3 * 1.0e-3;
        const double pgas = pg_from_rho(temp, rho_cgs);
        const double pe = pe_from_pg(temp, pgas);
        return pe / (BK * temp) * 1.0e6;
    }

    double ne_from_pgas_m3(double temp, double pgas_pa) const {
        const double pgas_cgs = pgas_pa * 10.0;
        const double pe = pe_from_pg(temp, pgas_cgs);
        return pe / (BK * temp) * 1.0e6;
    }

    void thermodynamics_from_pgas_si(double temp, double pgas_pa,
                                     double& rho_kg_m3, double& ne_m3) const {
        const double pgas_cgs = pgas_pa * 10.0;
        const double pe = pe_from_pg(temp, pgas_cgs);
        rho_kg_m3 = rho_from_pe(temp, pe) * 1.0e3;
        ne_m3 = pe / (BK * temp) * 1.0e6;
    }

    void continuum_state_si(double temp, double pgas_pa, double& rho_kg_m3,
                            double& xna_cm3, double& xne_cm3, double* n) const {
        const double pgas = pgas_pa * 10.0;
        const double pe = pe_from_pg(temp, pgas);
        rho_kg_m3 = rho_from_pe(temp, pe) * 1.0e3;
        xna_cm3 = (pgas-pe)/(BK*temp);
        xne_cm3 = pe/(BK*temp);
        background_partials(temp, pgas, pe, n);
    }

    void given_state_si(double temp, double pgas_pa, double& rho_kg_m3, double& ne_m3,
                        double& neutral_m3, double& protons_m3) const {
        const double pgas = pgas_pa * 10.0;
        const double pe = pe_from_pg(temp, pgas);
        rho_kg_m3 = rho_from_pe(temp, pe) * 1.0e3;
        ne_m3 = pe / (BK * temp) * 1.0e6;
        double xpa[8]={},u[8]={}; int count=0;
        ion_partials(0,temp,pgas,pe,xpa,0); partition_f(0,temp,0,u,count);
        neutral_m3 = xpa[0]*u[0]*1.0e6;
        const GasResult h=gasc(temp,pe);
        protons_m3 = h.f2*h.phtot/(temp*BK)*1.0e6;
    }

    double kurucz_lower_population_m3(double temp,double pgas_pa,int atomic_number,
                                      int stage,double energy_j,double statistical_weight) const {
        if(atomic_number<1 || atomic_number>99 || stage<0) throw std::runtime_error("invalid Kurucz species");
        const double pgas=pgas_pa*10.0, pe=pe_from_pg(temp,pgas);
        double xpa[8]={}; ion_partials(atomic_number-1,temp,pgas,pe,xpa,0);
        if(stage>=8) throw std::runtime_error("unsupported Kurucz ion stage");
        return xpa[stage]*statistical_weight*std::exp(-energy_j/(BK*1.0e-7*temp))*1.0e6;
    }

    // As kurucz_lower_population_m3, but at a given electron density instead of the LTE pe of (T, P): the metals in
    // LTE at another EOS's pe (HSEMHS eos.model = "nlte"). With the LTE ne of (T, P) it is kurucz_lower_population_m3.
    double kurucz_lower_population_given_ne_m3(double temp,double pgas_pa,double ne_m3,int atomic_number,
                                               int stage,double energy_j,double statistical_weight) const {
        if(atomic_number<1 || atomic_number>99 || stage<0) throw std::runtime_error("invalid Kurucz species");
        if(!(ne_m3>0.0)) throw std::runtime_error("electron density must be positive");
        const double pgas=pgas_pa*10.0, pe=ne_m3*1.0e-6*BK*temp;
        if(!(pe<pgas)) throw std::runtime_error("electron pressure must be below the gas pressure");
        double xpa[8]={}; ion_partials(atomic_number-1,temp,pgas,pe,xpa,0);
        if(stage>=8) throw std::runtime_error("unsupported Kurucz ion stage");
        return xpa[stage]*statistical_weight*std::exp(-energy_j/(BK*1.0e-7*temp))*1.0e6;
    }

    double neutral_hydrogen_m3(double temp,double pgas_pa) const {
        const double pgas=pgas_pa*10.0,pe=pe_from_pg(temp,pgas);
        double xpa[8]={},u[8]={}; int count=0;
        ion_partials(0,temp,pgas,pe,xpa,0); partition_f(0,temp,0,u,count);
        return xpa[0]*u[0]*1.0e6;
    }

    // Free electrons per hydrogen nucleus given by the metals in LTE at electron pressure pe [dyn cm^-2]: the NCONTR
    // elements after hydrogen up to their second ionization, the metal term g1 of pe_pg and gasc. dm is dm/dpe.
    double metal_electrons_per_h(double temp,double pe,double& dm) const {
        const double theta=5040.0/temp;
        double u[8]; int count=0; double m=0.0; dm=0.0;
        for(int ii=1;ii<NCONTR;++ii) {
            const double alfai=ABUND[ii]/ABUND[0];
            partition_f(ii,temp,3,u,count);
            const double a=saha(theta,el[ii].eion[0],u[0],u[1],1.0);     // first ionization: a/pe
            const double b=saha(theta,el[ii].eion[1],u[1],u[2],1.0);     // second: b/pe
            // (a/pe)(1+2b/pe) / (1+(a/pe)(1+b/pe)), multiplied out by pe^2
            const double num=a*pe+2.0*a*b, den=pe*pe+a*pe+a*b;
            m+=alfai*num/den;
            dm+=alfai*(a*den-num*(2.0*pe+a))/(den*den);
        }
        return m;
    }

    // gasc with the ratio r = n(H+)/n(H I) given (non-LTE hydrogen) instead of LTE Saha: at electron pressure pe the
    // hydrogen fractions of phtot (n_H k T) in H I (f1), H+ (f2 = r f1), H- (f3), H2+ (f4) and H2 (f5, molecules), with H-,
    // H2 and H2+ in LTE relative to H I and H+ (the H2 constants of pe_pg, as FIX_GASC_H2), the metals in LTE (g1), and
    // f1 + f2 + f3 + 2 f4 + 2 f5 = 1. phtot = pe / fe, fe = f2 - f3 + f4 + g1 (charge conservation); pg the gas pressure.
    struct GasRatioResult { double pg, fe, f1, f2, f3, f4, f5, phtot; };
    GasRatioResult gasc_given_ratio(double t, double pe, double ratio) const {
        const double theta = 5040.0 / t;
        double cmol[2];
        molecb(theta, cmol);
        const double k4 = pe * std::pow(10.0, acota(cmol[0], -30.0, 30.0));
        const double k5 = pe * std::pow(10.0, acota(cmol[1], -30.0, 30.0));
        double u[8];
        int count = 0;
        partition_f(0, t, 0, u, count);
        const double g2 = ratio;
        const double g3 = 1.0 / saha(theta, 0.754, 1.0, u[0], pe);
        double dm = 0.0;
        const double g1 = metal_electrons_per_h(t, pe, dm);
        const double a = 1.0 + g2 + g3;
        const double e = g2 / k5 * k4;
        const double b = 2.0 * (1.0 + e);
        const double c = k5;
        const double d = g2 - g3;
        const double c1 = c * b * b + a * d * b - e * a * a;
        const double c2 = 2.0 * a * e - d * b + a * b * g1;
        const double c3 = -(e + b * g1);
        double f1 = 0.5 * c2 / c1;
        f1 = -f1 + sign(1.0, c1) * std::sqrt(f1 * f1 - c3 / c1);
        double f5 = (1.0 - a * f1) / b;
        double f4 = e * f5;
        const double f3 = g3 * f1;
        const double f2 = g2 * f1;
        double fe = f2 - f3 + f4 + g1;
        double phtot = pe / fe;
        if (f5 <= 1.0e-5) {                                              // the refinement of pe_pg, at the shim's tolerance
            const double k6 = k5 / pe * f1 * f1;
            const double k7 = f2 - f3 + g1;
            double change = 1.0;
            for (int it = 0; change > 1.0e-10 && it < 50; ++it) {
                const double previous = f5;
                f5 = phtot * k6;
                f4 = e * f5;
                fe = k7 + f4;
                phtot = pe / fe;
                change = 0.5 * std::abs(f5 - previous) / (f5 + previous);
            }
        }
        const double pg = pe * (1.0 + (f1 + f2 + f3 + f4 + f5 + ab_others) / fe);
        return {pg, fe, f1, f2, f3, f4, f5, phtot};
    }

    // Charge conservation for a given r = n(H+)/n(H I) and total hydrogen n_H [m^-3]: the electron pressure pe [dyn cm^-2]
    // at which gasc_given_ratio holds n_H, i.e. n_e = n(H+) - n(H-) + n(H2+) + metal electrons. phtot rises with pe; the root
    // is bracketed from pe0 (used if positive) by factors of 10, then found by Illinois regula falsi in ln pe. A pe at which
    // fe <= 0 (more H- than positive charge) lies above the root. Returns the gasc evaluations, or -1.
    int charge_balance_given_ratio(double t, double ratio, double hydrogen_m3, double pe0, double& pe,
                                   GasRatioResult& out) const {
        if (!(t > 0.0) || !(ratio >= 0.0) || !(hydrogen_m3 > 0.0) || !std::isfinite(t) || !std::isfinite(ratio) ||
            !std::isfinite(hydrogen_m3)) return -1;
        const double target = std::log(hydrogen_m3 * 1.0e-6 * BK * t);           // ln phtot wanted
        int evaluations = 0;
        auto residual = [&](double x) -> double {
            out = gasc_given_ratio(t, std::exp(x), ratio); ++evaluations;
            if (!(out.phtot > 0.0) || !std::isfinite(out.phtot)) return 1.0e3;
            return std::log(out.phtot) - target;
        };
        double x0 = (pe0 > 0.0 && std::isfinite(pe0)) ? std::log(pe0) : target - 2.0;
        double h0 = residual(x0);
        double x1 = x0, h1 = h0;
        const double step = h0 > 0.0 ? -2.302585092994046 : 2.302585092994046;
        for (int it = 0; it < 80 && (h1 > 0.0) == (h0 > 0.0); ++it) { x0 = x1; h0 = h1; x1 = x0 + step; h1 = residual(x1); }
        if ((h1 > 0.0) == (h0 > 0.0)) return -1;
        double lo = h0 < 0.0 ? x0 : x1, hlo = h0 < 0.0 ? h0 : h1;           // residual < 0
        double hi = h0 < 0.0 ? x1 : x0, hhi = h0 < 0.0 ? h1 : h0;           // residual > 0
        int side = 0;
        for (int it = 0; it < 200; ++it) {
            const double x = (lo * hhi - hi * hlo) / (hhi - hlo);
            const double h = residual(x);
            if (std::abs(h) <= 1.0e-14 || hi - lo <= 1.0e-13) { pe = std::exp(x); return evaluations; }
            if (h < 0.0) { lo = x; hlo = h; if (side == -1) hhi *= 0.5; side = -1; }
            else { hi = x; hhi = h; if (side == 1) hlo *= 0.5; side = 1; }
        }
        return -1;
    }

private:
    std::array<double, 99> ABUND{};
    std::vector<double> tpf;
    std::array<Element, 99> el;
    double avw = 0.0;
    double rho_from_H = 0.0;
    double ab_others = 0.0;

    void init_pf_data(const char* pf_path) {
        std::ifstream in(pf_path, std::ios::binary);
        if (!in) throw std::runtime_error(std::string("Could not open PF file: ") + pf_path);
        const uint32_t npf = read_u32_be(in);
        tpf.resize(npf);
        for (uint32_t i = 0; i < npf; ++i) tpf[i] = read_f64_be(in);

        for (size_t ii = 0; ii < el.size(); ++ii) {
            Element e;
            e.npf = read_u32_be(in);
            e.nstage = read_u32_be(in);
            if (e.nstage == 0 || e.nstage > MAX_ION_STAGES) {
                throw std::runtime_error("Partition-function ion-stage count exceeds the fixed 8-stage workspace");
            }
            e.pf.resize(size_t(npf) * e.nstage);
            for (double& v : e.pf) v = read_f64_be(in);
            e.eion.resize(e.nstage);
            for (double& v : e.eion) v = read_f64_be(in) * HH * CC / EV;
            el[ii] = std::move(e);
        }
    }

    static double acota(double x, double x0, double x1) {
        if (x < x0) x = x0;
        if (x > x1) x = x1;
        return x;
    }

    static double acotasig(double x, double x0, double x1) {
        if (x < 0.0) return -acota(-x, x0, x1);
        return acota(x, x0, x1);
    }

    static double sign(double a, double b) {
        return std::abs(a) * (b / std::abs(b));
    }

    static void molecb(double X, double y[2]) {
        y[0] = -11.206998 + X * (2.7942767 + X * (7.9196803E-2 - X * 2.4790744E-2));
        y[1] = -12.533505 + X * (4.9251644 + X * (-5.6191273E-2 + X * 3.2687661E-3));
    }

    double itep1(const std::vector<double>& x, const double* y, double xx) const {
        if (xx <= x.front()) return y[0];
        if (xx >= x.back()) return y[x.size() - 1];
        auto it = std::upper_bound(x.begin(), x.end(), xx);
        size_t p0 = size_t(it - x.begin());
        size_t p1 = p0 - 1;
        const double dx = x[p1] - x[p0];
        const double u1 = (xx - x[p0]) / dx;
        const double u0 = 1.0 - u1;
        return u0 * y[p0] + u1 * y[p1];
    }

    void partition_f(int n, double t, int only, double* out, int& count) const {
        if (n < 0 || n >= int(el.size())) throw std::runtime_error("invalid partition-function element index");
        if (only < 0 || only > MAX_ION_STAGES) throw std::runtime_error(
            "requested partition-function stage count exceeds the fixed 8-stage workspace");
        const Element& e = el[n];
        if (e.nstage == 0 || e.nstage > MAX_ION_STAGES) throw std::runtime_error(
            "invalid partition-function ion-stage count");
        count = int(e.nstage);
        if (only > 0) count = std::min(count, only);
        for (int ii = 0; ii < count; ++ii) {
            out[ii] = itep1(tpf, e.pf.data() + size_t(ii) * tpf.size(), t);
        }
        for (int ii = count; ii < only; ++ii) out[ii] = 0.0;
        if (only > 0) count = only;
    }

    double saha(double theta, double eion, double u1, double u2, double pe) const {
        return u2 * std::exp(2.302585093 * (9.0804625434325867 - theta * eion)) /
               (u1 * pe * std::pow(theta, 2.5));
    }

    void ion_partials(int atom, double temp, double pgas, double pe,
                      double* xpa, int requested) const {
        double u[8]; int count=0; partition_f(atom,temp,requested,u,count);
        const double xna=(pgas-pe)/(BK*temp), xne=pe/(BK*temp);
        const double ntot=xna*ABUND[atom];
        xpa[0]=1.0;
        for (int stage=1;stage<count;++stage)
            xpa[stage]=2.0*SAHA_FAC*(u[stage]/u[stage-1])*std::pow(temp,1.5)*
                std::exp(-el[atom].eion[stage-1]*EV/(temp*BK))/xne;
        for (int stage=count-1;stage>0;--stage) xpa[0]=1.0+xpa[0]*xpa[stage];
        xpa[0]=1.0/xpa[0];
        for (int stage=1;stage<count;++stage) xpa[stage]*=xpa[stage-1];
        for (int stage=0;stage<count;++stage) xpa[stage]*=ntot/u[stage];
    }

    void background_partials(double temp,double pgas,double pe,double* n) const {
        double x[8] = {};
        ion_partials(1,temp,pgas,pe,x,3); n[3]=x[0]; n[4]=x[1]; n[5]=x[2];
        ion_partials(5,temp,pgas,pe,x,0); n[6]=x[0];
        ion_partials(12,temp,pgas,pe,x,0); n[7]=x[0];
        ion_partials(13,temp,pgas,pe,x,0); n[8]=x[0]; n[9]=x[1];
        ion_partials(19,temp,pgas,pe,x,0); n[10]=x[0]; n[11]=x[1];
        ion_partials(11,temp,pgas,pe,x,0); n[12]=x[0]; n[13]=x[1];
        ion_partials(25,temp,pgas,pe,x,0); n[14]=x[0];
        ion_partials(6,temp,pgas,pe,x,0); n[15]=x[0];
        ion_partials(7,temp,pgas,pe,x,0); n[16]=x[0];
        const GasResult h=gasc(temp,pe);
        n[0]=h.f1*h.phtot/(temp*BK)*0.5;
        n[1]=h.f2*h.phtot/(temp*BK);
        n[2]=h.f3*h.phtot/(temp*BK);
    }

    double init_pe_from_pg(double t, double pg) const {
        const double nu = ABUND[0];
        const double saha_h = std::pow(10.0, -0.4771 + 2.5 * std::log10(t) -
                                             std::log10(pg) - (13.6 * 5040.0 / t));
        const double aaa = 1.0 + saha_h;
        const double bbb = -(nu - 1.0) * saha_h;
        const double ccc = -saha_h * nu;
        const double ybh = (-bbb + std::sqrt(bbb * bbb - 4.0 * aaa * ccc)) / (2.0 * aaa);
        return pg * ybh / (1.0 + ybh);
    }

    double pe_from_pg(double t, double pg) const {
        double dif = 1.1;
        double pe = init_pe_from_pg(t, pg);
        double ope = pe;
        int it = 0;
        double fe = 0.0;
        while ((std::abs(dif) > PREC) && (it < 250)) {
            pe = (ope + pe) * 0.5;
            ope = pe;
            auto out = pe_pg(t, pe, pg);
            pe = out.first;
            fe = out.second;
            (void)fe;
            dif = 2.0 * std::abs(pe - ope) / (pe + ope);
            it += 1;
        }
        return pe;
    }

    std::pair<double, double> pe_pg(double t, double pe_in, double pgas) const {
        double pe = pe_in;
        double g1 = 0.0;
        const double theta = 5040.0 / t;
        double g4 = 0.0, g5 = 0.0;
        if (pe < 0.0) {
            pe = 1.0e-15;
        } else {
            double cmol[2];
            molecb(theta, cmol);
            cmol[0] = acota(cmol[0], -30.0, 30.0);
            cmol[1] = acota(cmol[1], -30.0, 30.0);
            g4 = pe * std::pow(10.0, cmol[0]);
            g5 = pe * std::pow(10.0, cmol[1]);
        }

        double u[8];
        int count = 0;
        partition_f(0, t, 3, u, count);
        const double g2 = saha(theta, el[0].eion[0], u[0], u[1], pe);
        double g3 = saha(theta, 0.754, 1.0, u[0], pe);
        g3 = 1.0 / acota(g3, 1.0e-30, 1.0e30);

        for (int ii = 1; ii < NCONTR; ++ii) {
            const double alfai = ABUND[ii] / ABUND[0];
            partition_f(ii, t, 3, u, count);
            const double aa = saha(theta, el[ii].eion[0], u[0], u[1], pe);
            const double bb = saha(theta, el[ii].eion[1], u[1], u[2], pe);
            const double cc = 1.0 + aa * (1.0 + bb);
            g1 += alfai / cc * aa * (1.0 + 2.0 * bb);
        }

        double a = 1.0 + g2 + g3;
        const double b = 2.0 * (1.0 + g2 / g5 * g4);
        const double c = g5;
        double d = g2 - g3;
        const double e = g2 / g5 * g4;
        a = acotasig(a, 1.0e-15, 1.0e15);
        d = acotasig(d, 1.0e-15, 1.0e15);

        const double c1 = c * b * b + a * d * b - e * a * a;
        const double c2 = 2.0 * a * e - d * b + a * b * g1;
        const double c3 = -(e + b * g1);
        double f1 = 0.5 * c2 / c1;
        f1 = -f1 + sign(1.0, c1) * std::sqrt(f1 * f1 - c3 / c1);
        double f5 = (1.0 - a * f1) / b;
        double f4 = e * f5;
        const double f3 = g3 * f1;
        const double f2 = g2 * f1;
        double fe = acota(f2 - f3 + f4 + g1, 1.0e-30, 1.0e30);
        double phtot = pe / fe;

        if (f5 <= 1.0e-4) {
            double diff = 1.0;
            const double const6 = g5 / pe * f1 * f1;
            const double const7 = f2 - f3 + g1;
            int it = 0;
            while ((diff > 1.0e-5) && (it < 5)) {
                const double of5 = f5;
                f5 = phtot * const6;
                f4 = e * f5;
                fe = const7 + f4;
                phtot = pe / fe;
                diff = 0.5 * std::abs(f5 - of5) / (f5 + of5);
                it += 1;
            }
        }

        pe = pgas / (1.0 + (f1 + f2 + f3 + f4 + f5 + ab_others) / fe);
        if (pe <= 0.0) pe = 1.0e-15;
        return {pe, fe};
    }

    GasResult gasc(double t, double pe) const {
        const double theta = 5040.0 / t;
        double cmol[2];
        molecb(theta, cmol);
        const double g4 = std::pow(10.0, cmol[0]);
        const double g5 = std::pow(10.0, cmol[1]);

        double u[8];
        int count = 0;
        partition_f(0, t, 0, u, count);
        const double g2 = saha(theta, el[0].eion[0], u[0], u[1], pe);
        const double g3 = 1.0 / saha(theta, 0.754, 1.0, u[0], pe);
        double g1 = 0.0;

        for (int ii = 1; ii < NCONTR; ++ii) {
            const double alfai = ABUND[ii] / ABUND[0];
            partition_f(ii, t, 3, u, count);
            const double aa = saha(theta, el[ii].eion[0], u[0], u[1], pe);
            const double bb = saha(theta, el[ii].eion[1], u[1], u[2], pe);
            const double cc = 1.0 + aa * (1.0 + bb);
            const double pp_i = alfai / cc;
            g1 += pp_i * aa * (1.0 + 2.0 * bb);
        }

        const double a = 1.0 + g2 + g3;
        const double e = g2 / g5 * g4;
        const double b = 2.0 * (1.0 + e);
        const double c = g5;
        const double d = g2 - g3;
        const double c1 = c * b * b + a * d * b - e * a * a;
        const double c2 = 2.0 * a * e - d * b + a * b * g1;
        const double c3 = -(e + b * g1);
        double f1 = 0.5 * c2 / c1;
        f1 = -f1 + sign(1.0, c1) * std::sqrt(f1 * f1 - c3 / c1);
        double f5 = (1.0 - a * f1) / b;
        double f4 = e * f5;
        const double f3 = g3 * f1;
        const double f2 = g2 * f1;
        double fe = f2 - f3 + f4 + g1;
        double phtot = pe / fe;

        if (f5 <= 1.0e-5) {
            double diff = 1.0;
            const double const6 = g5 / pe * f1 * f1;
            const double const7 = f2 - f3 + g1;
            int it = 0;
            while ((diff > 1.0e-5) && (it < 5)) {
                const double of5 = f5;
                f5 = phtot * const6;
                f4 = e * f5;
                fe = const7 + f4;
                phtot = pe / fe;
                diff = 0.5 * std::abs(f5 - of5) / (f5 + of5);
                it += 1;
            }
        }

        const double pg = pe * (1.0 + (f1 + f2 + f3 + f4 + f5 + ab_others) / fe);
        return {pg,fe,f1,f2,f3,phtot};
    }

    double pg_from_pe(double t, double pe) const {
        return gasc(t, pe).pg;
    }

    std::pair<double, double> pg_from_pe_get_fe(double t, double pe) const {
        const auto out = gasc(t, pe);
        return {out.pg, out.fe};
    }

    double rho_from_pe(double temp, double pe) const {
        const auto out = pg_from_pe_get_fe(temp, pe);
        return pe * rho_from_H / (out.second * temp);
    }

    double pg_from_rho(double temp, double rho) const {
        const double xna = rho / avw;
        double a = 0.001;
        if (temp > 8000.0) a = 0.5;
        else if (temp > 4000.0) a = 0.1;
        else if (temp > 2000.0) a = 0.01;

        const double xne = a * xna / (1.0 - a);
        double pgas = (xna + xne) * BK * temp;
        double pe = pe_from_pg(temp, pgas);
        double irho = rho_from_pe(temp, pe);

        double dif = 1.0;
        int it = 0;
        while ((dif >= PREC) && (it < 100)) {
            pe *= (1.0 + rho / irho) * 0.5;
            irho = rho_from_pe(temp, pe);
            dif = std::abs((irho - rho) / rho);
            it += 1;
        }
        return pg_from_pe(temp, pe);
    }
};

int witt_ne(
    const char* pf_path,
    const double* temp,
    const double* thermodynamic_input,
    float* ne_m3,
    std::size_t n,
    int threads,
    int show_progress,
    bool input_is_pgas
) {
    try {
        WittEOS eos(pf_path);
        if (n == 0) return 0;

        unsigned int nthreads = threads > 0
            ? static_cast<unsigned int>(threads)
            : std::thread::hardware_concurrency();
        if (nthreads == 0) nthreads = 1;
        if (n < nthreads) nthreads = static_cast<unsigned int>(std::max<std::size_t>(n, 1));

        std::atomic<std::size_t> completed{0};
        std::atomic<bool> done{false};

        std::thread progress_thread;
        if (show_progress) {
            progress_thread = std::thread([&]() {
                using clock = std::chrono::steady_clock;
                const auto start_time = clock::now();
                while (!done.load(std::memory_order_relaxed)) {
                    const std::size_t current = completed.load(std::memory_order_relaxed);
                    const double fraction = static_cast<double>(current) / static_cast<double>(n);
                    const auto elapsed = std::chrono::duration<double>(clock::now() - start_time).count();
                    const double rate = elapsed > 0.0 ? static_cast<double>(current) / elapsed : 0.0;
                    std::cerr << (input_is_pgas ? "\rwitt-pgas ne: " : "\rwitt-rho ne: ")
                              << std::min(100.0, fraction * 100.0) << "% "
                              << current << "/" << n
                              << " [" << static_cast<std::uint64_t>(rate) << " cell/s]"
                              << std::flush;
                    std::this_thread::sleep_for(std::chrono::milliseconds(500));
                }
                const auto elapsed = std::chrono::duration<double>(clock::now() - start_time).count();
                const double rate = elapsed > 0.0 ? static_cast<double>(n) / elapsed : 0.0;
                std::cerr << (input_is_pgas ? "\rwitt-pgas ne: 100% " : "\rwitt-rho ne: 100% ")
                          << n << "/" << n
                          << " [" << static_cast<std::uint64_t>(rate) << " cell/s]"
                          << std::endl;
            });
        }

        auto worker = [&](std::size_t begin, std::size_t end) {
            std::size_t since_update = 0;
            for (std::size_t i = begin; i < end; ++i) {
                const double ne = input_is_pgas
                    ? eos.ne_from_pgas_m3(temp[i], thermodynamic_input[i])
                    : eos.ne_from_rho_m3(temp[i], thermodynamic_input[i]);
                ne_m3[i] = static_cast<float>(ne);
                ++since_update;
                if (show_progress && since_update >= 1024) {
                    completed.fetch_add(since_update, std::memory_order_relaxed);
                    since_update = 0;
                }
            }
            if (show_progress && since_update > 0) {
                completed.fetch_add(since_update, std::memory_order_relaxed);
            }
        };

        try {
            std::vector<std::thread> pool;
            pool.reserve(nthreads);
            const std::size_t block = (n + nthreads - 1) / nthreads;
            for (unsigned int t = 0; t < nthreads; ++t) {
                const std::size_t begin = std::min<std::size_t>(t * block, n);
                const std::size_t end = std::min<std::size_t>(begin + block, n);
                if (begin >= end) break;
                pool.emplace_back(worker, begin, end);
            }
            for (auto& thread : pool) {
                thread.join();
            }
            if (show_progress) {
                completed.store(n, std::memory_order_relaxed);
                done.store(true, std::memory_order_relaxed);
                progress_thread.join();
            }
        } catch (...) {
            if (show_progress) {
                done.store(true, std::memory_order_relaxed);
                if (progress_thread.joinable()) progress_thread.join();
            }
            throw;
        }
        return 0;
    } catch (...) {
        return 1;
    }
}

template <typename Function>
int parallel_cells(std::size_t n, int requested_threads, Function&& function) {
    if (n == 0) return 0;
    unsigned int nthreads = requested_threads > 0
        ? static_cast<unsigned int>(requested_threads)
        : std::thread::hardware_concurrency();
    if (nthreads == 0) nthreads = 1;
    nthreads = static_cast<unsigned int>(std::min<std::size_t>(nthreads, n));
    if (nthreads == 1) {
        try {
            for (std::size_t index = 0; index < n; ++index) function(index);
            return 0;
        } catch (...) {
            return 1;
        }
    }
    std::atomic<bool> failed{false};
    std::vector<std::thread> pool;
    pool.reserve(nthreads);
    const std::size_t block = (n + nthreads - 1) / nthreads;
    for (unsigned int thread = 0; thread < nthreads; ++thread) {
        const std::size_t begin = std::min<std::size_t>(thread * block, n);
        const std::size_t end = std::min<std::size_t>(begin + block, n);
        if (begin >= end) break;
        pool.emplace_back([&, begin, end]() {
            try {
                for (std::size_t index = begin; index < end; ++index) function(index);
            } catch (...) {
                failed.store(true, std::memory_order_relaxed);
            }
        });
    }
    for (auto& thread : pool) thread.join();
    return failed.load(std::memory_order_relaxed) ? 1 : 0;
}

}  // namespace

extern "C" int witt_ne_from_rho(
    const char* pf_path,
    const double* temp,
    const double* rho_kg_m3,
    float* ne_m3,
    std::size_t n,
    int threads,
    int show_progress
) {
    return witt_ne(
        pf_path, temp, rho_kg_m3, ne_m3, n, threads, show_progress, false
    );
}

extern "C" int witt_ne_from_pgas(
    const char* pf_path,
    const double* temp,
    const double* pgas_pa,
    float* ne_m3,
    std::size_t n,
    int threads,
    int show_progress
) {
    return witt_ne(
        pf_path, temp, pgas_pa, ne_m3, n, threads, show_progress, true
    );
}

extern "C" int witt_thermodynamics_from_pgas(
    const char* pf_path, const double* temp, const double* pgas_pa,
    double* rho_kg_m3, double* ne_m3, std::size_t n
) {
    try {
        WittEOS eos(pf_path);
        return parallel_cells(n, 1, [&](std::size_t i) {
            eos.thermodynamics_from_pgas_si(temp[i],pgas_pa[i],rho_kg_m3[i],ne_m3[i]);
        });
    } catch (...) {
        return 1;
    }
}

extern "C" int witt_thermodynamics_from_pgas_parallel(
    const char* pf_path, const double* temp, const double* pgas_pa,
    double* rho_kg_m3, double* ne_m3, std::size_t n, int threads
) {
    try {
        WittEOS eos(pf_path);
        return parallel_cells(n, threads, [&](std::size_t i) {
            eos.thermodynamics_from_pgas_si(temp[i],pgas_pa[i],rho_kg_m3[i],ne_m3[i]);
        });
    } catch (...) {
        return 1;
    }
}

extern "C" int witt_given_state_parallel(
    const char* pf_path, const double* temp, const double* pgas_pa,
    double* rho_kg_m3, double* ne_m3, double* neutral_m3, double* protons_m3,
    std::size_t n, int threads
) {
    try {
        WittEOS eos(pf_path);
        return parallel_cells(n, threads, [&](std::size_t i) {
            eos.given_state_si(temp[i],pgas_pa[i],rho_kg_m3[i],ne_m3[i],neutral_m3[i],protons_m3[i]);
        });
    } catch (...) {
        return 1;
    }
}

extern "C" int witt_continuum_state_from_pgas(
    const char* pf_path, const double* temp, const double* pgas_pa,
    double* rho_kg_m3, double* xna_cm3, double* xne_cm3,
    double* partials, std::size_t n
) {
    try {
        WittEOS eos(pf_path);
        return parallel_cells(n, 1, [&](std::size_t i) {
            eos.continuum_state_si(temp[i],pgas_pa[i],rho_kg_m3[i],xna_cm3[i],
                                   xne_cm3[i],partials+17*i);
        });
    } catch (...) {
        return 1;
    }
}

extern "C" int witt_continuum_state_from_pgas_parallel(
    const char* pf_path, const double* temp, const double* pgas_pa,
    double* rho_kg_m3, double* xna_cm3, double* xne_cm3,
    double* partials, std::size_t n, int threads
) {
    try {
        WittEOS eos(pf_path);
        return parallel_cells(n, threads, [&](std::size_t i) {
            eos.continuum_state_si(temp[i],pgas_pa[i],rho_kg_m3[i],xna_cm3[i],
                                   xne_cm3[i],partials+17*i);
        });
    } catch (...) {
        return 1;
    }
}

extern "C" int witt_kurucz_populations_from_pgas(
    const char* pf_path,const double* temp,const double* pgas_pa,
    int atomic_number,int stage,double energy_j,double statistical_weight,
    double* lower_population_m3,double* neutral_hydrogen_m3,std::size_t n
) {
    try {
        WittEOS eos(pf_path);
        for(std::size_t i=0;i<n;++i) {
            lower_population_m3[i]=eos.kurucz_lower_population_m3(temp[i],pgas_pa[i],atomic_number,stage,energy_j,statistical_weight);
            neutral_hydrogen_m3[i]=eos.neutral_hydrogen_m3(temp[i],pgas_pa[i]);
        }
        return 0;
    } catch(...) { return 1; }
}

extern "C" void* witt_create_backend(const char* pf_path) {
    try { return new WittEOS(pf_path); } catch(...) { return nullptr; }
}

extern "C" void witt_destroy_backend(void* backend) {
    delete static_cast<WittEOS*>(backend);
}

extern "C" int witt_continuum_state(
    void* backend,const double* temp,const double* pgas_pa,
    double* rho_kg_m3,double* xna_cm3,double* xne_cm3,double* partials,std::size_t n
) {
    try {
        if(!backend) return 1;
        const WittEOS& eos=*static_cast<WittEOS*>(backend);
        for(std::size_t i=0;i<n;++i) {
            eos.continuum_state_si(temp[i],pgas_pa[i],rho_kg_m3[i],xna_cm3[i],xne_cm3[i],partials+17*i);
        }
        return 0;
    } catch(...) { return 1; }
}

extern "C" int witt_kurucz_populations(
    void* backend,const double* temp,const double* pgas_pa,
    int atomic_number,int stage,double energy_j,double statistical_weight,
    double* lower_population_m3,double* neutral_hydrogen_m3,std::size_t n
) {
    try {
        if(!backend) return 1;
        const WittEOS& eos=*static_cast<WittEOS*>(backend);
        for(std::size_t i=0;i<n;++i) {
            lower_population_m3[i]=eos.kurucz_lower_population_m3(temp[i],pgas_pa[i],atomic_number,stage,energy_j,statistical_weight);
            neutral_hydrogen_m3[i]=eos.neutral_hydrogen_m3(temp[i],pgas_pa[i]);
        }
        return 0;
    } catch(...) { return 1; }
}

// Lower-level populations of a Kurucz line at given electron densities (the metals in LTE at that pe); no neutral H, which
// the caller takes from its own EOS.
extern "C" int witt_kurucz_populations_given_ne(
    void* backend,const double* temp,const double* pgas_pa,const double* ne_m3,
    int atomic_number,int stage,double energy_j,double statistical_weight,
    double* lower_population_m3,std::size_t n
) {
    try {
        if(!backend) return 1;
        const WittEOS& eos=*static_cast<WittEOS*>(backend);
        for(std::size_t i=0;i<n;++i) {
            lower_population_m3[i]=eos.kurucz_lower_population_given_ne_m3(temp[i],pgas_pa[i],ne_m3[i],atomic_number,stage,energy_j,statistical_weight);
        }
        return 0;
    } catch(...) { return 1; }
}

// Free electrons per hydrogen nucleus from the metals in LTE at given electron densities [m^-3] (charge conservation).
extern "C" int witt_metal_electrons_parallel(
    const char* pf_path,const double* temp,const double* ne_m3,double* electrons_per_h,std::size_t n,int threads
) {
    try {
        WittEOS eos(pf_path);
        return parallel_cells(n,threads,[&](std::size_t i) {
            if(!(temp[i]>0.0) || !(ne_m3[i]>0.0)) throw std::runtime_error("temperature and electron density must be positive");
            double dm=0.0; electrons_per_h[i]=eos.metal_electrons_per_h(temp[i],ne_m3[i]*1.0e-6*BK*temp[i],dm);
        });
    } catch(...) { return 1; }
}

// Charge conservation per cell with non-LTE hydrogen: r = n(H+)/n(H I) and the total hydrogen density [m^-3] given, H-, H2
// and H2+ in LTE relative to H I and H+, the metals in LTE (WittEOS::charge_balance_given_ratio). Returns per cell n_e, H I,
// H+, H-, H2 (molecules), H2+ [m^-3] and the gas pressure [Pa]; ne_guess_m3 and evaluations may be null.
extern "C" int witt_charge_balance_parallel(
    const char* pf_path,const double* temp,const double* proton_ratio,const double* hydrogen_m3,const double* ne_guess_m3,
    double* ne_m3,double* neutral_m3,double* protons_m3,double* hminus_m3,double* h2_m3,double* h2plus_m3,double* pgas_pa,
    int* evaluations,std::size_t n,int threads
) {
    try {
        WittEOS eos(pf_path);
        return parallel_cells(n,threads,[&](std::size_t i) {
            const double kt=BK*temp[i];                                  // erg
            const double pe0=ne_guess_m3 ? ne_guess_m3[i]*1.0e-6*kt : 0.0;
            double pe=0.0; WittEOS::GasRatioResult r{};
            const int count=eos.charge_balance_given_ratio(temp[i],proton_ratio[i],hydrogen_m3[i],pe0,pe,r);
            if(evaluations) evaluations[i]=count;
            if(count<0) throw std::runtime_error("charge balance failed");
            const double nh=r.phtot/kt*1.0e6;                            // m^-3
            ne_m3[i]=pe/kt*1.0e6; neutral_m3[i]=r.f1*nh; protons_m3[i]=r.f2*nh; hminus_m3[i]=r.f3*nh;
            h2plus_m3[i]=r.f4*nh; h2_m3[i]=r.f5*nh; pgas_pa[i]=0.1*r.pg;
        });
    } catch(...) { return 1; }
}
