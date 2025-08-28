// This program calculates Eq. (14), Term 1
// from T. Gehrmann, "QCD corrections to the longitudinally polarized Drell-Yan Process"

#include <iostream>
#include <fstream>
#include <LHAPDF/LHAPDF.h>
#include <cmath>

using namespace std;

// constants
const double alpha_em = 1.0/137.0;          // fine-structure constant
const double pi       = 3.141592653589793;

// Conversion factor: GeV^-2 -> nb
const double conv_nb = 3.89379338e5;        // nb * GeV^2

// =====================================================================
double Term1(double Q2, double xf, double tau, double M, double S, LHAPDF::PDF* pdf){
    // prefactor from Eq. 14
    const double prefactor = 4.0 * pi * alpha_em * alpha_em / (9.0 * S * M * M);

    // x1^0 and x2^0 from kinematics
    const double x1_0 = (xf + sqrt(xf*xf + 4.0*tau)) / 2.0;
    const double x2_0 = (-xf + sqrt(xf*xf + 4.0*tau)) / 2.0;

    // check validity
    if (x1_0 <= 0 || x1_0 > 1 || x2_0 <= 0 || x2_0 > 1) return 0.0;

    double sum_f = 0.0;

    // loop over flavors: d(1), u(2), s(3), c(4)
    for(int f = 1; f <= 4; ++f){
        double qf1  = pdf->xfxQ(f,  x1_0, sqrt(Q2)) / x1_0;   // quark PDF at x1
        double aqf1 = pdf->xfxQ(-f, x1_0, sqrt(Q2)) / x1_0;   // anti-quark PDF at x1
        double qf2  = pdf->xfxQ(f,  x2_0, sqrt(Q2)) / x2_0;   // quark PDF at x2
        double aqf2 = pdf->xfxQ(-f, x2_0, sqrt(Q2)) / x2_0;   // anti-quark PDF at x2

        // quark charge
        double charge = 0.0;
        if (f==1 || f==3) charge = -1.0/3.0;   // d, s
        if (f==2 || f==4) charge =  2.0/3.0;   // u, c
        double ef2 = charge * charge;

        sum_f += ef2 * (qf1*aqf2 + qf2*aqf1);
    }

    // Jacobian factor
    double den = 2.0 * M / (x1_0 + x2_0);

    // Term 1 in Eq. (14), converted to nb/GeV
    double First_Term = -conv_nb * prefactor * sum_f * den;

    return First_Term;  // nb/GeV
}
// =====================================================================

int main() {
    double M   = 4.0;            // invariant mass [GeV]
    double Q2  = M * M;          // Q^2 = M^2
    double S   = 1538.2;         // hadron-hadron COM energy squared [GeV^2]
    double tau = M*M / S;

    // load PDF set
    auto pdf = LHAPDF::mkPDF("CT10nlo", 0);

    ofstream outputFile("Eqn_14_Term1_sigmaDY_vs_xf.txt");
    if (!outputFile) {
        cerr << "Error opening file!" << endl;
        return 1;
    }

    outputFile << "# xf   SigmaDY_Term1 [nb/GeV]\n";

    for(double xf = -0.70; xf <= 0.70 + 1e-12; xf += 0.05){
        double sigmaDYT1 = Term1(Q2, xf, tau, M, S, pdf);

        cerr << "xf = " << xf << "   sigmaDYT1 = " << sigmaDYT1 << " nb/GeV" << endl;
        outputFile << xf << "  " << sigmaDYT1 << "\n";
    }

    outputFile.close();
    cout << "Output written to Eqn_14_Term1_sigmaDY_vs_xf.txt (units: nb/GeV)" << endl;

    return 0;
}

