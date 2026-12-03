// Self-check: solve alkalinity for [H+] by bisection (independent of the
// Newton solver) using the returned DIC and CO2, and compare with the input.
#include "calc_dic.hpp"
#include <cmath>
#include <cstdio>
using namespace calcdic;

static double alk_from_h(double h, double dic, double T, double S, double tp, double tsi) {
    const double k1 = chem::k1_mb(T, S), k2 = chem::k2_mb(T, S);
    const double kb = chem::kb_dicks(T, S), kw = chem::kw_mill(T, S);
    const double ksi = chem::k1si_ym95(T, S), kp2 = chem::kp2_ym95(T, S), kp3 = chem::kp3_ym95(T, S);
    const double tb = chem::tb_uppst(S) * 1e6;
    const double d = h * h + k1 * h + k1 * k2;
    const double hco3 = dic * k1 * h / d, co3 = dic * k1 * k2 / d;
    const double ab = tb * kb / (h + kb), asi = tsi * ksi / (h + ksi);
    // phosphate: proper species with Kp1 omitted as in the original (K2,K3 only form)
    const double h2 = 1.0 + h / kp2 + kp3 / h, h3 = 1.0 + h / kp3 + h * h / (kp2 * kp3);
    const double ap = tp * (1.0 / h2 + 2.0 / h3);
    return hco3 + 2 * co3 + ab + asi + ap + (kw / h - h) * 1e6;
}

int main() {
    struct C { double talk, pco2, T, S, tp, tsi; } cases[] = {
        {2300, 380, 20, 35, 0, 0}, {2300, 380, 20, 35, 1.5, 10},
        {2250, 800, 5, 34, 2, 30}, {2400, 280, 28, 36, 0.5, 2}, {2000, 500, 10, 20, 1, 5}};
    int bad = 0;
    for (auto& c : cases) {
        double dic = calc_dic(c.talk, c.pco2, c.T, c.S, c.tp, c.tsi);
        // find [H+] consistent with CO2 = solco2kg*pco2:  CO2 = dic*h^2/(h^2+k1h+k1k2)
        const double co2 = chem::solco2kg(c.T, c.S) * c.pco2;
        double lo = 1e-12, hi = 1e-5;
        for (int i = 0; i < 200; ++i) {
            double m = std::sqrt(lo * hi);
            double d = m * m + chem::k1_mb(c.T, c.S) * m + chem::k1_mb(c.T, c.S) * chem::k2_mb(c.T, c.S);
            double co2m = dic * m * m / d;
            (co2m < co2 ? lo : hi) = m;
        }
        double h = std::sqrt(lo * hi);
        double alk = alk_from_h(h, dic, c.T, c.S, c.tp, c.tsi);
        double err = alk - c.talk;
        std::printf("TA=%6.0f pCO2=%4.0f T=%4.1f S=%4.1f -> DIC=%9.4f  pH(SWS)=%.4f  alk residual=%+.2e\n",
                    c.talk, c.pco2, c.T, c.S, dic, -std::log10(h), err);
        if (std::fabs(err) > 1e-2) ++bad;
    }
    std::printf(bad ? "FAILED\n" : "all checks passed\n");
    return bad;
}
