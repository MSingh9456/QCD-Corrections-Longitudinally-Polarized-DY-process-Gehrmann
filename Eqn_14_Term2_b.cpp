// This program calculates Eq. (14), Term 2(b)
// from T. Gehrmann, "QCD corrections to the longitudinally polarized Drell–Yan Process"

#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <LHAPDF/LHAPDF.h>

using namespace std;

// ------------------- constants -------------------
const double alpha_em = 1.0/137.0;                 // fine-structure constant
const double pi       = 3.141592653589793;
const double CF       = 4.0/3.0;                    // C_F for SU(3)
const double conv_nb  = 3.89379338e5;               // GeV^-2 -> nb
const int ARRAY_SIZE = 2000;

// Spectral Function Class
class SpectralFunction {
public:
    void DSG20R(double A, double B, int N, double X[], int &NP);
    double DRG20R(double A, double B, int N, double CF[]);
};

// Generate Gauss-Legendre Quadrature Nodes
void SpectralFunction::DSG20R(double A, double B, int N, double X[], int &NP) {
    double Y[11] = {0.0, 0.9931285991, 0.9639719272, 0.9122344282, 0.8391169718,
                    0.7463319064, 0.6360536807, 0.5108670019, 0.3737060887,
                    0.2277858511, 0.0765265211};

    NP = 20 * N;
    double DINT = (B - A) / N;
    double DELT = 0.5 * DINT;
    double ORIG = A - DELT;
    int I1 = -20;

    for (int i = 0; i < N; ++i) {
        ORIG += DINT;
        double DORIG = 2 * ORIG;
        I1 += 20;
        int I2 = I1 + 21;

        for (int j = 1; j <= 10; ++j) {
            int J1 = I1 + j;
            int J2 = I2 - j;
            X[J1] = ORIG - DELT * Y[j];
            X[J2] = DORIG - X[J1];
        }
    }
}

// Compute the Gauss Quadrature Integral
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
            CR += W[j] * (CF[J1] + CF[J2]);
        }
    }

    return CR * 0.5 * (B - A) / N;
}


// ---------- Distribution function: combination of PDFs used in the integrand ----------
// Returns sum_f = sum_f e_f^2 [ q_f(x1)*qbar_f(x2) + q_f(x2)*qbar_f(x1) ].
// Uses PDG-like flavor IDs: d=1, u=2, s=3, c=4 (matches many LHAPDF conventions)
double Distribution_Function2(double Q2, double x1, double x2, LHAPDF::PDF* pdf){
    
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

// ------------------- Term 2(b_12) (nb/GeV) -------------------
double Term2_b_12(double Q2, double xF, double tau, double M, double S, LHAPDF::PDF* pdf){
    // LO kinematics
    const double x1_0 = (xF + std::sqrt(xF*xF + 4.0*tau)) / 2.0;
    const double x2_0 = (-xF + std::sqrt(xF*xF + 4.0*tau)) / 2.0;
    //cerr << "x1_0 = " << x1_0 << " " << " x2_0 = " << x2_0 <<endl;
    if (x1_0 <= 0 || x1_0 > 1 || x2_0 <= 0 || x2_0 > 1)
        return 0.0;
    
    
    // prefactor for Eq.(14) Term 2(a):
    // (4π α^2)/(9 M^2 S) * (- αs CF /(2π))

    const double as = pdf->alphasQ(std::sqrt(Q2));
    const double pref_LO = 4.0*pi*alpha_em*alpha_em / (9.0 * S * M * M);
    const double pref_NLO = pref_LO * ( - as*CF / (2.0 * pi) );
    
    // Jacobian to go from d/dM^2 to d/dM, and 1/(x1^0+x2^0)
    const double jac = 2.0*M / (x1_0 + x2_0);
    
    SpectralFunction SF;
    double A = x2_0, B = 1.0;
    int N = 20, NP = 0;
    double x2_nodes[ARRAY_SIZE], f_x2[ARRAY_SIZE];

    SF.DSG20R(A, B, N, x2_nodes, NP);
   
    for (int i = 0; i < NP; ++i) {
        double x2 = x2_nodes[i];
        if (x2 <= 0.0 || x2 > 1.0) {
            f_x2[i] = 0.0;
            continue;
        }
        
        double log_term_A = log(x2_0 / x2);
        double numerator_A = x2_0 * x2_0 + x2 * x2;
        double denominator_A = x2 * x2 * (x2 - x2_0);

        double kernel_A = (1.0/x2) - (x2_0 / (x2 * x2)) - (numerator_A * log_term_A / denominator_A);

        double term_A = kernel_A * Distribution_Function2(Q2, x1_0, x2, pdf);
        
        double log_term_B = log(1-(x2_0/x2));
        double term_B1 = (x2_0 * x2_0 + x2 * x2) / (x2 * x2);
        double denominator_B = x2 - x2_0;
        
        double term_B = (term_B1 * Distribution_Function2(Q2, x1_0, x2, pdf) - 2 * Distribution_Function2(Q2, x1_0, x2_0, pdf)) * log_term_B / denominator_B;
        
        double log_term_C2 = log((1 - x1_0)/x1_0);
        double log_term_C1_num = (x1_0 + x2_0) * (1 - x1_0);
        double log_term_C1_den = x1_0 * (x1_0 + x2);
        double log_term_C1 = log(log_term_C1_num / log_term_C1_den);
        double term_C1 = (x2_0 * x2_0 + x2 * x2) * log_term_C1 / (x2 * x2);
        double denominator_C = x2 - x2_0;
        
        double term_C = (term_C1 * Distribution_Function2(Q2, x1_0, x2, pdf) -  2 * log_term_C2 * Distribution_Function2(Q2, x1_0, x2_0, pdf)) / denominator_C ;
        
        f_x2[i] = term_A + term_B + term_C ;
    }
    
    double Int2b_12 = SF.DRG20R(A, B, N, f_x2);
    
    return pref_NLO * conv_nb * jac * Int2b_12;
}

// ------------------- Term 2(b_21) (nb/GeV) -------------------
double Term2_b_21(double Q2, double xF, double tau, double M, double S, LHAPDF::PDF* pdf){
    // LO kinematics
    const double x1_0 = (xF + std::sqrt(xF*xF + 4.0*tau)) / 2.0;
    const double x2_0 = (-xF + std::sqrt(xF*xF + 4.0*tau)) / 2.0;
    //cerr << "x1_0 = " << x1_0 << " " << " x2_0 = " << x2_0 <<endl;
    if (x1_0 <= 0 || x1_0 > 1 || x2_0 <= 0 || x2_0 > 1)
        return 0.0;
    
    
    // prefactor for Eq.(14) Term 2(a):
    // (4π α^2)/(9 M^2 S) * (- αs CF /(2π))

    const double as = pdf->alphasQ(std::sqrt(Q2));
    const double pref_LO = 4.0*pi*alpha_em*alpha_em / (9.0 * S * M * M);
    const double pref_NLO = pref_LO * ( - as*CF / (2.0 * pi) );
    
    // Jacobian to go from d/dM^2 to d/dM, and 1/(x1^0+x2^0)
    const double jac = 2.0*M / (x1_0 + x2_0);
    
    SpectralFunction SF;
    double A = x1_0, B = 1.0;
    int N = 20, NP = 0;
    double x1_nodes[ARRAY_SIZE], f_x1[ARRAY_SIZE];

    SF.DSG20R(A, B, N, x1_nodes, NP);
   
    for (int i = 0; i < NP; ++i) {
        double x1 = x1_nodes[i];
        if (x1 <= 0.0 || x1 > 1.0) {
            f_x1[i] = 0.0;
            continue;
        }
        
        double log_term_A = log(x1_0 / x1);
        double numerator_A = x1_0 * x1_0 + x1 * x1;
        double denominator_A = x1 * x1 * (x1 - x1_0);

        double kernel_A = (1.0/x1) - (x1_0 / (x1 * x1)) - (numerator_A * log_term_A / denominator_A);

        double term_A = kernel_A * Distribution_Function2(Q2, x1, x2_0, pdf);
        
        double log_term_B = log(1-(x1_0/x1));
        double term_B1 = (x1_0 * x1_0 + x1 * x1) / (x1 * x1);
        double denominator_B = x1 - x1_0;
        
        double term_B = (term_B1 * Distribution_Function2(Q2, x1, x2_0, pdf) - 2 * Distribution_Function2(Q2, x1_0, x2_0, pdf)) * log_term_B / denominator_B;
        
        double log_term_C2 = log((1 - x2_0)/x2_0);
        double log_term_C1_num = (x2_0 + x1_0) * (1 - x2_0);
        double log_term_C1_den = x2_0 * (x2_0 + x1);
        double log_term_C1 = log(log_term_C1_num / log_term_C1_den);
        double term_C1 = (x1_0 * x1_0 + x1 * x1) * log_term_C1 / (x1 * x1);
        double denominator_C = x1 - x1_0;
        
        double term_C = (term_C1 * Distribution_Function2(Q2, x1, x2_0, pdf) -  2 * log_term_C2 * Distribution_Function2(Q2, x1_0, x2_0, pdf)) / denominator_C ;
        
        f_x1[i] = term_A + term_B + term_C ;
    }
    
    double Int2b_21 = SF.DRG20R(A, B, N, f_x1);
    
    return pref_NLO * conv_nb * jac * Int2b_21;
}


int main() {
    // Setup kinematics
    double M   = 4.0;            // [GeV]
    double Q2  = M*M;            // Q^2 = M^2
    double S   = 1538.2;         // [GeV^2]
    double tau = M*M / S;

    // Load a PDF set (NOTE: this is unpolarized; use a polarized set for Δq)
    auto pdf = LHAPDF::mkPDF("CT10nlo", 0);

    ofstream output("Eqn_14_Term2_b_sigmaDY_vs_xf.txt");
    if (!output) {
        cerr << "Error opening output file!\n";
        return 1;
    }

    output << "# xf   SigmaDY_Term2_b [nb/GeV]\n";

    for (double xF = -0.70; xF <= 0.70 + 1e-12; xF += 0.05) {
        double sigmaDY_T2b = Term2_b_12(Q2, xF, tau, M, S, pdf) + Term2_b_21(Q2, xF, tau, M, S, pdf);
        cerr  << "xf = " << xF << "   sigmaDY_Term2_b = " << sigmaDY_T2b << " nb/GeV\n";
        output << xF << "  " << sigmaDY_T2b << "\n";
    }

    output.close();
    cout << "Output written to Eqn_14_Term2_b_sigmaDY_vs_xf.txt (units: nb/GeV)\n";
    return 0;
}
