// This program calculates Eq. (14), Term 2(a)
// from T. Gehrmann, "QCD corrections to the longitudinally polarized Drell–Yan Process"

#include <iostream>
#include <fstream>
#include <LHAPDF/LHAPDF.h>
#include <cmath>

using namespace std;

// ------------------- constants -------------------
const double alpha_em = 1.0/137.0;                 // fine-structure constant
const double pi       = 3.141592653589793;
const double CF       = 4.0/3.0;                    // C_F for SU(3)
const double conv_nb  = 3.89379338e5;               // GeV^-2 -> nb

// ------------------- Li2 (dilog) for 0<=x<=1 -------------------
double Li2(double x) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return pi*pi/6.0;

    // reflection for stability near x~1
    if (x > 0.5) {
        double lx  = std::log(x);
        double l1x = std::log(1.0 - x);
        // Li2(x) + Li2(1-x) = pi^2/6 - ln x ln(1-x)
        return pi*pi/6.0 - lx*l1x - Li2(1.0 - x);
    }

    // power series for |x| <= 0.5
    double term = x;
    double sum  = term;             // k=1 term = x/1^2
    for (int k = 2; k < 200; ++k) {
        term *= x;                  // x^k
        double add = term / (double(k)*double(k));
        sum += add;
        if (std::fabs(add) < 1e-15) break;
    }
    return sum;
}

// ------------------- Kernel K(x1^0, x2^0) -------------------
double KernelK(double x1_0, double x2_0) {
    // domain checks (logs require 0<x<1)
    if (x1_0 <= 0.0 || x1_0 >= 1.0 || x2_0 <= 0.0 || x2_0 >= 1.0) return 0.0;

    double Li2_x1 = Li2(x1_0);
    double Li2_x2 = Li2(x2_0);

    double ln1_x1 = std::log(1.0 - x1_0);
    double ln1_x2 = std::log(1.0 - x2_0);

    double ln_x1  = std::log(x1_0/(1.0 - x1_0));
    double ln_x2  = std::log(x2_0/(1.0 - x2_0));

    double K = (pi*pi/3.0 - 8.0)
             + 2.0*Li2_x1 + 2.0*Li2_x2
             + ln1_x1*ln1_x1 + ln1_x2*ln1_x2
             + 2.0*ln_x1*ln_x2;

    return K;
}

// ------------------- Term 2(a) (nb/GeV) -------------------
double Term2_a(double Q2, double xF, double tau, double M, double S, LHAPDF::PDF* pdf){
    // LO kinematics
    const double x1_0 = (xF + std::sqrt(xF*xF + 4.0*tau)) / 2.0;
    const double x2_0 = (-xF + std::sqrt(xF*xF + 4.0*tau)) / 2.0;

    // validity: PDFs & logs need 0<x<1
    if (x1_0 <= 0.0 || x1_0 >= 1.0 || x2_0 <= 0.0 || x2_0 >= 1.0) return 0.0;

    // PDFs f(x,Q) = xfxQ / x  (NOTE: use a polarized set if you want Δq)
    double sum_f = 0.0;
    for (int f = 1; f <= 4; ++f) {  // d(1), u(2), s(3), c(4)
        double qf1  = pdf->xfxQ( f,  x1_0, std::sqrt(Q2)) / x1_0;
        double aqf1 = pdf->xfxQ(-f,  x1_0, std::sqrt(Q2)) / x1_0;
        double qf2  = pdf->xfxQ( f,  x2_0, std::sqrt(Q2)) / x2_0;
        double aqf2 = pdf->xfxQ(-f,  x2_0, std::sqrt(Q2)) / x2_0;

        double charge = 0.0;
        if (f==1 || f==3) charge = -1.0/3.0;   // d, s
        if (f==2 || f==4) charge =  2.0/3.0;   // u, c
        double ef2 = charge*charge;

        sum_f += ef2 * (qf1*aqf2 + qf2*aqf1);  // replace with Δq for polarized PDFs
    }

    // αs(Q)
    const double as = pdf->alphasQ(std::sqrt(Q2));

    // prefactor for Eq.(14) Term 2(a):
    // (4π α^2)/(9 M^2 S) * (- αs CF /(2π))
    const double pref_LO = 4.0*pi*alpha_em*alpha_em / (9.0 * S * M * M);
    const double pref_NLO = pref_LO * ( - as * CF / (2.0 * pi) );

    // Jacobian to go from d/dM^2 to d/dM, and 1/(x1^0+x2^0)
    const double jac = 2.0*M / (x1_0 + x2_0);

    // kernel K(x1^0, x2^0)
    const double K = KernelK(x1_0, x2_0);

    // Final: convert GeV^-2 to nb  -> nb/GeV
    double term2a = conv_nb * pref_NLO * sum_f * jac * K;

    return term2a; // nb/GeV
}

int main() {
    // Setup kinematics
    double M   = 4.0;            // [GeV]
    double Q2  = M*M;            // Q^2 = M^2
    double S   = 1538.2;         // [GeV^2]
    double tau = M*M / S;

    // Load a PDF set (NOTE: this is unpolarized; use a polarized set for Δq)
    auto pdf = LHAPDF::mkPDF("CT10nlo", 0);

    ofstream output("Eqn_14_Term2_a_sigmaDY_vs_xf.txt");
    if (!output) {
        cerr << "Error opening output file!\n";
        return 1;
    }

    output << "# xf   SigmaDY_Term2_a [nb/GeV]\n";

    for (double xF = -0.70; xF <= 0.70 + 1e-12; xF += 0.05) {
        double sigmaDY_T2a = Term2_a(Q2, xF, tau, M, S, pdf);
        cerr  << "xf = " << xF << "   sigmaDY_Term2_a = " << sigmaDY_T2a << " nb/GeV\n";
        output << xF << "  " << sigmaDY_T2a << "\n";
    }

    output.close();
    cout << "Output written to Eqn_14_Term2_a_sigmaDY_vs_xf.txt (units: nb/GeV)\n";
    return 0;
}

