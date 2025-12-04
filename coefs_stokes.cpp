#include "coefs_stokes.h"
#include <cmath>
#include <iostream>

double avg(double phiP, double phi){
    return phiP*0.5 + phi*0.5;
}

double convx(double un, double ue, double us, double uw, double vn, double vs, std::vector<double> &dx
            , std::vector<double> &dy, int i, int j){
    //if I haven't changed dramatically since this moment, my intent is dx[0] = dx del control volume de la cel·la i,j 
    //Same with dy ofc
    //Also P is at i,j so xPosition[i], and yPosition[j]
    return vn*un*dx[i] + ue*ue*dy[j] - vs*us*dx[i] - uw*uw*dy[j];
}

double convy(double vn, double ve, double vs, double vw, double ue, double uw, std::vector<double> &dx
            , std::vector<double> &dy, int i, int j){

    return vn*vn*dx[i] + ue*ve*dy[j] - vs*vs*dx[i] - vw*uw*dy[j];
}

double diffx(double uN, double uE, double uS, double uW, double uP, double mu, std::vector<double> &dx
            , std::vector<double>& xPosition, std::vector<double> &dy, std::vector<double>& yPosition
            , int i, int j, int N, std::vector<double> &CoefP){

    //let us recall that coef P is actually the (?)
    double dN, dE, dS, dW;
    dN = (yPosition[i-1]-yPosition[i]);
    dE = (xPosition[j+1]-xPosition[j]);
    dS = (yPosition[i]-yPosition[i+1]);
    dW = (xPosition[j]-xPosition[j-1]);                                          
                                                                        //crec i espero
    return mu*(uN*dx[i]/dN + uE*dy[j]/dE + uS*dx[i]/dS + uW*dy[j]/dW + CoefP[idx(i,j,N+1)]*uP); //el signe - dins el coef
}

double diffy(double vN, double vE, double vS, double vW, double vP, double mu, std::vector<double> &dx
    , std::vector<double>& xPosition, std::vector<double> &dy, std::vector<double>& yPosition
    , int i, int j, int N, std::vector<double> &CoefP){

    double dN, dE, dS, dW;
    dN = (yPosition[i-1]-yPosition[i]);
    dE = (xPosition[j+1]-xPosition[j]);
    dS = (yPosition[i]-yPosition[i+1]);
    dW = (xPosition[j]-xPosition[j-1]);                                          
                                                                        //crec i espero
    return mu*(vN*dx[i]/dN + vE*dy[j]/dE + vS*dx[i]/dS + vW*dy[j]/dW + CoefP[idx(i,j,N)]*vP);
}

double Ppcoef(int N, int i, int j, double q, int M){
    return 2*(q+1/q)-static_cast<double>(i==1||i==M)/q-static_cast<double>(j==1||j==N)*q; 
}

double Tpcoef(int N, int i, int j, double q, int M){
    return 2*(q+1/q)+static_cast<double>(i==1||i==M)/q+static_cast<double>(j==1||j==N)*q; 
}


