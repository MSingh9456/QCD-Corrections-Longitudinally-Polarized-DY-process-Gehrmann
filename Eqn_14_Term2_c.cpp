// This program calculates Eq. (14), Term 2(c)
// from T. Gehrmann, "QCD corrections to the longitudinally polarized Drell–Yan Process"

#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <memory>
#include <LHAPDF/LHAPDF.h>

using namespace std;

// ------------------- constants -------------------
const double alpha_em = 1.0/137.0;                 // fine-structure constant
const double pi       = 3.141592653589793;
const double CF       = 4.0/3.0;                   // C_F for SU(3)
const double conv_nb  = 3.89379338e5;              // GeV^-2 -> nb (if you need)
const int ARRAY_SIZE = 2000;

// Spectral Function Class (Gauss-Legendre 20-point per subinterval)
class SpectralFunction {
public:
    // Fill nodes X[0..NP-1] for integral over [A,B] using N subintervals (NP = 20*N)
    void DSG20R(double A, double B, int N, double X[], int &NP);
    // Integrate over [A,B] using CF[0..NP-1] values (weights implied by 20-point rule per subinterval)
    double DRG20R(double A, double B, int N, double CF[]);
};

// Generate Gauss-Legendre Quadrature Nodes (fills indices 0..NP-1)
void SpectralFunction::DSG20R(double A, double B, int N, double X[], int &NP) {
    // 20-point nodes on interval [-1,1] are placed using symmetry using 10 positive roots
    const double Ypos[10] = {
        0.9931285991850949, 0.9639719272779138, 0.9122344282513259,
        0.8391169718222188, 0.7463319064601508, 0.6360536807265150,
        0.5108670019508271, 0.3737060887154195, 0.2277858511416451,
        0.07652652113349733
    };

    NP = 20 * N;
    double DINT = (B - A) / N;
    double halfD = 0.5 * DINT;

    int idx = 0;
    for (int i = 0; i < N; ++i) {
        double left = A + i * DINT;
        double mid  = left + halfD;
        // For each subinterval, map the 20-point symmetric nodes
        for (int j = 0; j < 10; ++j) {
            double xi_pos = mid + halfD * Ypos[j];   // right-side node
            double xi_neg = mid - halfD * Ypos[j];   // left-side node
            // store in order: negative (left) then positive (right) to match weight ordering in DRG20R
            X[idx++] = xi_neg;
            X[idx++] = xi_pos;
        }
    }
}

// Compute the Gauss Quadrature Integral; expects CF[0..NP-1]
double SpectralFunction::DRG20R(double A, double B, int N, double CF[]) {
    // 20-point weights corresponding to the symmetric nodes; stored as pairs (neg,pos)
    const double Wpos[10] = {
        0.01761400713915212, 0.04060142980038694, 0.06267204833410906,
        0.08327674157670475, 0.1019301198172404, 0.1181945319615184,
        0.1316886384491766, 0.1420961093183821, 0.1491729864726037,
        0.1527533871307258
    };

    // Build full weight array for 20 points per subinterval in the same ordering used in DSG20R
    int NP = 20 * N;
    double total = 0.0;
    int idx = 0;
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < 10; ++j) {
            // weight for negative node then positive node (same weight)
            double w = Wpos[j];
            total += w * CF[idx++]; // negative node
            total += w * CF[idx++]; // positive node
        }
    }

    // scale: integral over [A,B] is sum(weights*values) * (B-A)/(2*N) because nodes were mapped on each subinterval of width DINT
    double scale = 0.5 * (B - A) / N;
    return total * scale;
}

// ---------- Distribution function: combination of PDFs used in the integrand ----------
// Returns sum_f = sum_f e_f^2 [ q_f(x1)*qbar_f(x2) + q_f(x2)*qbar_f(x1) ].
// Uses PDG-like flavor IDs: d=1, u=2, s=3, c=4 (matches many LHAPDF conventions)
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

// ------------------- Term 2(c) (nb/GeV) -------------------
double Term2_c(double Q2, double xF, double tau, double M, double S, LHAPDF::PDF* pdf){
    // LO kinematics
    const double x1_0 = (xF + std::sqrt(xF*xF + 4.0*tau)) / 2.0;
    const double x2_0 = (-xF + std::sqrt(xF*xF + 4.0*tau)) / 2.0;

    // validity: PDFs & logs need 0<x<1
    if (x1_0 <= 0.0 || x1_0 >= 1.0 || x2_0 <= 0.0 || x2_0 >= 1.0) return 0.0;

    // αs(Q) at scale Q = sqrt(Q2)
    const double as = pdf->alphasQ(std::sqrt(Q2));

    // prefactor for Eq.(14) Term 2(c):
    // (4π α^2)/(9 M^2 S) * (- αs CF /(2π))
    const double pref_LO = 4.0 * pi * alpha_em * alpha_em / (9.0 * S * M * M);
    const double pref_NLO = pref_LO * (- as * CF / (2.0 * pi) );

    // Jacobian to go from d/dM^2 to d/dM
    const double jac = 2.0 * M;

    SpectralFunction sf;
    const double A1 = x1_0, B1 = 1.0;  // x1-limits
    const double A2 = x2_0, B2 = 1.0;  // x2-limits
    int N = 20, NP1 = 0, NP2 = 0;
    static double x1_nodes[ARRAY_SIZE];    // will be filled 0..NP1-1
    static double x2_nodes[ARRAY_SIZE];    // will be filled 0..NP2-1

    sf.DSG20R(A1, B1, N, x1_nodes, NP1);   // outer x1
    sf.DSG20R(A2, B2, N, x2_nodes, NP2);   // inner x2

    // Evaluate inner integral at each x1 node (use 0-based indices)
    static double inner_integral[ARRAY_SIZE]; // store inner integrals at indices 0..NP1-1
    static double f_x2[ARRAY_SIZE];           // temporary storage for inner integrand (0..NP2-1)

    for (int i = 0; i < NP1; ++i) {
        double x1 = x1_nodes[i];
        if (!(x1 > 0.0 && x1 < 1.0)) {
            inner_integral[i] = 0.0;
            continue;
        }

        // Build integrand values at x2 nodes (0..NP2-1)
        for (int j = 0; j < NP2; ++j) {
            double x2 = x2_nodes[j];
            if (!(x2 > 0.0 && x2 < 1.0) || (x1 + x2) == 0.0) {
                f_x2[j] = 0.0;
                continue;
            }

            // integrand factor from Eq (as in your original code)
            double num_A = (x1 + x2) * (x1_0 * x1_0 * x2_0 * x2_0);
            double den_A = x1 * x1 * x2 * x2 * (x1_0 + x2) * (x1 + x2_0);
            if (den_A == 0.0) {
                f_x2[j] = 0.0;
                continue;
            }
            double integrand_A = num_A / den_A;

            double num_B = (x2_0 * x2_0 + x2 * x2);
            double den_B = x2 * x2 * (x1_0 + x2_0);
            if (den_B == 0.0) {
                f_x2[j] = 0.0;
                continue;
            }
            double integrand_B = num_B / den_B;

            double num_C = (x1_0 * x1_0 + x1 * x1);
            double den_C = x1 * x1 * (x1_0 + x2_0);
            if (den_C == 0.0) {
                f_x2[j] = 0.0;
                continue;
            }
            double integrand_C = num_C / den_C;

            double num_D = 2.0;
            double den_D = (x1_0 + x2_0);
            if (den_D == 0.0) {
                f_x2[j] = 0.0;
                continue;
            }
            double integrand_D = num_D / den_D;

            // principal denominator — beware zeros
            double den = (x1 - x1_0) * (x2 - x2_0);
            if (den == 0.0) {
                f_x2[j] = 0.0;
                continue;
            }
            double integrand = 1.0 / den;

            // Distribution_Function2 computes the parton combination (∑ e_f^2 [q(x1) qbar(x2) + ...])
            double term_pdf_comb =
                integrand_A * Distribution_Function2(Q2, x1, x2, pdf)
              - integrand_B * Distribution_Function2(Q2, x1_0, x2, pdf)
              - integrand_C * Distribution_Function2(Q2, x1, x2_0, pdf)
              + integrand_D * Distribution_Function2(Q2, x1_0, x2_0, pdf);

            f_x2[j] = integrand * term_pdf_comb;
        }

        // integrate over x2 using Gauss weights routine (expects f_x2[0..NP2-1])
        inner_integral[i] = sf.DRG20R(A2, B2, N, f_x2);
    }

    // integrate the inner_integral over x1 (indices 0..NP1-1)
    double result = sf.DRG20R(A1, B1, N, inner_integral);

    // Final: convert GeV^-2 to nb  -> nb/GeV
    double term2c = conv_nb * jac * pref_NLO * result;

    return term2c; // nb/GeV
}

int main() {
    // Setup kinematics
    double M   = 4.0;            // [GeV]
    double Q2  = M*M;            // Q^2 = M^2
    double S   = 1538.2;         // [GeV^2]
    double tau = M*M / S;

    // Load a PDF set (NOTE: this is unpolarized; use a polarized set for Δq)
    // Adjust the PDF name to one installed on your system / LHAPDF version
    // mkPDF returns a shared_ptr<LHAPDF::PDF> in modern LHAPDF
    auto pdf = LHAPDF::mkPDF("CT10nlo", 0);

    ofstream output("Eqn_14_Term2_c_sigmaDY_vs_xf.txt");
    if (!output) {
        cerr << "Error opening output file!\n";
        return 1;
    }

    output << "# xf   SigmaDY_Term2_c [nb/GeV]\n";

    for (double xF = -0.70; xF <= 0.7000001; xF += 0.05) {
        double sigmaDY_T2c = Term2_c(Q2, xF, tau, M, S, pdf);
        cerr  << "xf = " << setw(6) << xF << "   sigmaDY_Term2_c = " << sigmaDY_T2c << " nb/GeV\n";
        output << xF << "  " << sigmaDY_T2c << "\n";
    }

    output.close();
    cout << "Output written to Eqn_14_Term2_c_sigmaDY_vs_xf.txt (units: nb/GeV)\n";
    return 0;
}

