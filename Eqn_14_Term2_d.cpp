// Eq14_Term2d_fixed.cpp
// This program calculates Eq. (14), Term 2(d)
// from T. Gehrmann, "QCD corrections to the longitudinally polarized Drell–Yan Process"

#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <LHAPDF/LHAPDF.h>

using namespace std;

// ------------------- constants -------------------
const double alpha_em = 1.0/137.0;                 // fine-structure constant
const double pi       = 3.141592653589793;
const double CF       = 4.0/3.0;                    // C_F for SU(3)
const double conv_nb  = 3.89379338e5;               // GeV^-2 -> nb (if you need)
const int ARRAY_SIZE = 2000;

// Spectral Function Class
class SpectralFunction {
public:
    void DSG20R(double A, double B, int N, double X[], int &NP);
    double DRG20R(double A, double B, int N, double CF[]);
};

// Generate Gauss-Legendre Quadrature Nodes (fills indices 1..NP)
void SpectralFunction::DSG20R(double A, double B, int N, double X[], int &NP) {
    double Y[11] = {0.0, 0.9931285991, 0.9639719272, 0.9122344282, 0.8391169718,
                    0.7463319064, 0.6360536807, 0.5108670019, 0.3737060887,
                    0.2277858511, 0.0765265211};

    NP = 20 * N;                       // number of nodes
    double DINT = (B - A) / N;
    double DELT = 0.5 * DINT;
    double ORIG = A - DELT;
    int I1 = -20;

    // We'll populate X[1..NP]
    for (int i = 0; i < N; ++i) {
        ORIG += DINT;
        double DORIG = 2.0 * ORIG;
        I1 += 20;
        int I2 = I1 + 21;

        for (int j = 1; j <= 10; ++j) {
            int J1 = I1 + j;       // runs 1..10, 21..30, ...
            int J2 = I2 - j;       // runs 20..11, 40..31, ...
            // Note: indexing intentionally 1-based; J1 and J2 will run from 1..20 per block
            X[J1] = ORIG - DELT * Y[j];
            X[J2] = DORIG - X[J1];
        }
    }
}

// Compute the Gauss Quadrature Integral; expects CF[1..NP]
double SpectralFunction::DRG20R(double A, double B, int N, double CF[]) {
    double W[11] = {0.0, 0.0176140071, 0.0406014298, 0.0626720483, 0.0832767415,
                    0.1019301198, 0.1181945319, 0.1316886384, 0.1420961093,
                    0.1491729864, 0.1527533871};

    double CR = 0.0;
    int I1 = -20;

    for (int i = 0; i < N; ++i) {
        I1 += 20;
        int I2 = I1 + 21;

        for (int j = 1; j <= 10; ++j) {
            int J1 = I1 + j;
            int J2 = I2 - j;
            CR += W[j] * (CF[J1] + CF[J2]); // CF indexed 1..NP
        }
    }

    return CR * 0.5 * (B - A) / N;
}

// ---------- Distribution function: combination of PDFs used in the integrand ----------
// Replace this with polarized PDFs / Δq versions as needed.
// Here it returns sum_f = sum_f e_f^2 [ q_f(x1)*qbar_f(x2) + q_f(x2)*qbar_f(x1) ].
double Distribution_Function2(double Q2, double x1, double x2, LHAPDF::PDF* pdf) {
    // safety: require x in (0,1)
    if (!(x1 > 0.0 && x1 < 1.0 && x2 > 0.0 && x2 < 1.0)) return 0.0;
    double Q = std::sqrt(Q2);

    double sum_f = 0.0;
    // flavors mapping: f = 1:d, 2:u, 3:s, 4:c
    for (int f = 1; f <= 4; ++f) {
        double q1  = pdf->xfxQ(f,  x1, Q) / x1;   // q(x1)
        double qb1 = pdf->xfxQ(-f, x1, Q) / x1;   // qbar(x1)
        double q2  = pdf->xfxQ(f,  x2, Q) / x2;   // q(x2)
        double qb2 = pdf->xfxQ(-f, x2, Q) / x2;   // qbar(x2)

        double charge = 0.0;
        if (f==1 || f==3) charge = -1.0/3.0;   // d, s
        if (f==2 || f==4) charge =  2.0/3.0;   // u, c
        double ef2 = charge * charge;

        sum_f += ef2 * ( q1 * qb2 + q2 * qb1 );
    }
    return sum_f;
}

// ------------------- Term 2(d) (nb/GeV) -------------------
double Term2_d(double Q2, double xF, double tau, double M, double S, LHAPDF::PDF* pdf){
    // LO kinematics
    const double x1_0 = (xF + std::sqrt(xF*xF + 4.0*tau)) / 2.0;
    const double x2_0 = (-xF + std::sqrt(xF*xF + 4.0*tau)) / 2.0;

    // validity: PDFs & logs need 0<x<1
    if (x1_0 <= 0.0 || x1_0 >= 1.0 || x2_0 <= 0.0 || x2_0 >= 1.0) return 0.0;

    // αs(Q) at scale Q = sqrt(Q2)
    const double as = pdf->alphasQ(std::sqrt(Q2));

    // prefactor for Eq.(14) Term 2(d):
    // (4π α^2)/(9 M^2 S) * (- αs CF /(2π))
    const double pref_LO = 4.0 * pi * alpha_em * alpha_em / (9.0 * S * M * M);
    const double pref_NLO = pref_LO * ( - as * CF / (2.0 * pi) );

    // Jacobian to go from d/dM^2 to d/dM
    const double jac = 2.0 * M;

    SpectralFunction sf;
    const double A1 = x1_0, B1 = 1.0;  // x1-limits
    const double A2 = x2_0, B2 = 1.0;  // x2-limits
    int N = 20, NP1 = 0, NP2 = 0;
    static double x1_nodes[ARRAY_SIZE];    // will be filled 1..NP1
    static double x2_nodes[ARRAY_SIZE];    // will be filled 1..NP2

    sf.DSG20R(A1, B1, N, x1_nodes, NP1);   // outer x1
    sf.DSG20R(A2, B2, N, x2_nodes, NP2);   // inner x2

    // Evaluate inner integral at each x1 node (use 1-based indices)
    static double inner_integral[ARRAY_SIZE]; // store inner integrals at indices 1..NP1
    static double f_x2[ARRAY_SIZE];           // temporary storage for inner integrand (1..NP2)

    for (int i = 1; i <= NP1; ++i) {
        double x1 = x1_nodes[i];
        if (!(x1 > 0.0 && x1 < 1.0)) {
            inner_integral[i] = 0.0;
            continue;
        }

        // Build integrand values at x2 nodes (1..NP2)
        for (int j = 1; j <= NP2; ++j) {
            double x2 = x2_nodes[j];
            if (!(x2 > 0.0 && x2 < 1.0) || (x1 + x2) == 0.0) {
                f_x2[j] = 0.0;
                continue;
            }

            // integrand factor from Eq (as in your original code) - ensure float
            double num = -2.0;
            double den = x1 * x2 * (x1 + x2);
            if (den == 0.0) {
                f_x2[j] = 0.0;
                continue;
            }

            double integrand = num / den;
            // Distribution_Function2 computes the parton combination (∑ e_f^2 [q(x1) qbar(x2) + ...])
            f_x2[j] = integrand * Distribution_Function2(Q2, x1, x2, pdf);
        }

        // integrate over x2 using Gauss weights routine (expects f_x2[1..NP2])
        inner_integral[i] = sf.DRG20R(A2, B2, N, f_x2);
    }

    // integrate the inner_integral over x1 (indices 1..NP1)
    double result = sf.DRG20R(A1, B1, N, inner_integral);

    // Final: convert GeV^-2 to nb  -> nb/GeV
    double term2d = conv_nb * jac * pref_NLO * result;
    
    return term2d; // nb/GeV
}


int main() {
    // Setup kinematics
    double M   = 4.0;            // [GeV]
    double Q2  = M*M;            // Q^2 = M^2
    double S   = 1538.2;         // [GeV^2]
    double tau = M*M / S;

    // Load a PDF set (NOTE: this is unpolarized; use a polarized set for Δq)
    // Adjust the PDF name to one installed on your system / LHAPDF version
    auto pdf = LHAPDF::mkPDF("CT10nlo", 0);

    ofstream output("Eqn_14_Term2_d_sigmaDY_vs_xf.txt");
    if (!output) {
        cerr << "Error opening output file!\n";
        return 1;
    }

    output << "# xf   SigmaDY_Term2_d [nb/GeV]\n";

    for (double xF = -0.70; xF <= 0.70 + 1e-12; xF += 0.05) {
        double sigmaDY_T2d = Term2_d(Q2, xF, tau, M, S, pdf);
        cerr  << "xf = " << setw(6) << xF << "   sigmaDY_Term2_d = " << sigmaDY_T2d << " nb/GeV\n";
        output << xF << "  " << sigmaDY_T2d << "\n";
    }

    output.close();
    cout << "Output written to Eqn_14_Term2_d_sigmaDY_vs_xf.txt (units: nb/GeV)\n";
    return 0;
}

