#ifndef COEFS_STOKES_H
#define COEFS_STOKES_H

#include <vector>
#include "mainfx.h"

double avg(double phiP, double phi);
double convx(double un, double ue, double us, double uw, double vn, double vs, std::vector<double> &dx
    , std::vector<double> &dy, int i, int j);
double convy(double vn, double ve, double vs, double vw, double ue, double uw, std::vector<double> &dx
    , std::vector<double> &dy, int i, int j);
double diffx(double uN, double uE, double uS, double uW, double uP, double mu, std::vector<double> &dx
    , std::vector<double>& xPosition, std::vector<double> &dy, std::vector<double>& yPosition
    , int i, int j, int N, std::vector<double> &CoefP);
double diffy(double vN, double vE, double vS, double vW, double vP, double mu, std::vector<double> &dx
    , std::vector<double>& xPosition, std::vector<double> &dy, std::vector<double>& yPosition
    , int i, int j, int N, std::vector<double> &CoefP);
double Ppcoef(int N, int i, int j, double q, int M);
double Tpcoef(int N, int i, int j, double q, int M);



#endif
