#include <iostream>
#include <fstream>
#include <math.h> // To use pow
#include <vector> // To use vectors
#include <chrono>
#include <iomanip>
#include <string> 

#include "coefs_stokes.h"
#include "operations_vectors.h"
#include "mainfx.h"
#include "matrix_print.h"
using namespace std;


int main(void){

    double L=1.0, rho = 1, mu = 0.71, cp=1,g,beta=7100,Thot=0.5,Tcold=-0.5,Tinf=0,lambda=1,Ra;
    double dt, time=0, t;
    int iter=0, maxiter=30000, TSteps=1;
    double epsilon = 0.000001,StationaryEpsilon = 0.00001;
    double C, K, Press;
    double Tn,Te,Ts,Tw;
    double Omega = 1.9;
    double PressureError = 0, StationaryError = 0;
    double I,J;
    double vmax,umax,Umax,Vmax;
    int M,N;
    //Aqui hi ha unes variables adimensaionals que son les tipiques de x/L, T' = T-Tcold/(Thot-Tcold), uL/alpha
    //Llavors, com que per mi la alpha es 1 per l'eleccio de mu = 0.71, en lloc de cp = 0.71, L = 1, i Thot = 1,
    //Tcold = 0, totes les variables d'aqui ja estan en aqusta base, i haurien de quadrar amb les taules donades
    //i tal.
    
    




    
    std::cout << "Enter the value of the Rayleigh number: " << std::endl;
    cin >> Ra;
    if(Ra!=1000 && Ra!=10000 && Ra!= 100000 && Ra!= 1000000){
        std::cout << "Enter a valid Rayleigh." << std::endl;
        return 1;
    }
    //cp*g*beta*rho^2/(lambda*mu) = Ra. mu = 0.71, rho approx 1.12, beta doncs fem 7100, i aixi beta/mu = 10000
    //i llavors g = Ra/10000
    g = Ra/10000;
    std::cout << "With the given values, the Prandtl number is Pr = " << mu*cp/lambda << std::endl;
    std::cout << "The gravitational acceleration in this planet is g = " << g << std::endl;
    t = 10;
    std::cout << "Duration of the simulation of the system in seconds unless convergence is achieved earlier is: " << t << " seconds." << std::endl;
    std::cout << "Enter the number of horizontal nodes, N (must be an integer): ";
    cin >> N;
    std::cout << "Enter the number of vertical nodes, M (must be an integer): ";
    cin >> M; 
    double dx = L/N; //millor al final no introdueixo un dy...
    double dy = L/M; //ara que pringat
   


    C = min(0.2*dx,0.2*dy);
    K = min(0.12*rho*dx*dx/mu, 0.12*rho*dy*dy/mu); //ajudeta amb aquestes variables que les tenim lliures
    dt = min(C,K);
 

    //CFL (Courant–Friedrichs–Lewy) condition – convective stability and
    //Diffusion (viscous) stability criterion
    //no se segur si es dx*dy ara, pero em sembla probable, es veu que es min(dx,dy)
    std::cout << "convective stability and CFL conditions C_conv = dt/dx, C_diff = mu*dt/(rho*dx*dx), and their dy equivalents yield dt = " << dt << std::endl;
       
    
    std::cout << "Time steps to be carried out unless stationary state is reached before: " << TSteps << std::endl;



    using namespace std::chrono;
    // Start global timer
    auto start = high_resolution_clock::now();


    //time to get all the vectors for each mesh now
    std::vector<double> PressureCoefN(M*N,0);
    std::vector<double> PressureCoefE(M*N,0);
    std::vector<double> PressureCoefS(M*N,0);
    std::vector<double> PressureCoefW(M*N,0);
    std::vector<double> PressureCoefP(M*N,0);
    std::vector<double> dxPressure(N,dx);
    std::vector<double> dyPressure(M,dy);
    std::vector<double> PxPosition(N,dx/2);
    std::vector<double> PyPosition(M,L-dy/2);
    for(int i = 1; i < N;i++){
        PxPosition[i] = PxPosition[0]+i*dx;
    }
    for(int i = 1; i < M;i++){
        PyPosition[i] = PyPosition[0]-i*dy;
    }
    getCoefs(PressureCoefN,PressureCoefE,PressureCoefS,PressureCoefW,PressureCoefP,M,N,dxPressure,PxPosition
        ,dyPressure,PyPosition);


    std::vector<double> VCoefN((M+1)*N,0);
    std::vector<double> VCoefE((M+1)*N,0);
    std::vector<double> VCoefS((M+1)*N,0);
    std::vector<double> VCoefW((M+1)*N,0);
    std::vector<double> VCoefP((M+1)*N,0);
    std::vector<double> dxV(N,dx);
    std::vector<double> dyV(M+1,dy); //Realment per com estan posats els control volumes (CV) i com he volgut
                                     //definir jo el que son els valors d'aquest vector en alguns crec que hauria 
                                     //de posar de valor dy/2 que es la part del control volume que es troba
                                     //dins del sistema. Pero crec que puc no ferho perque com totes les velocitats
                                     //per alla son 0 no afecta, veurem.
                                     //millor ho faig be i ja esta
    dyV[0] = dy/2;
    dyV[M] = dy/2;
    std::vector<double> VxPosition(N,dx/2);
    std::vector<double> VyPosition(M+1,L);
    for(int i = 1; i < N;i++){
        VxPosition[i] = VxPosition[i-1] + avg(dxV[i-1],dxV[i]); 
    }
    VyPosition[1] = VyPosition[0] - dyV[0] - dyV[1]/2;
    for(int i = 2; i < M; i++){
        VyPosition[i] = VyPosition[i-1] - avg(dyV[i],dyV[i-1]);
    }
    getCoefs(VCoefN,VCoefE,VCoefS,VCoefW,VCoefP,M+1,N,dxV,VxPosition,dyV,VyPosition);


    std::vector<double> UCoefN(M*(N+1),0);
    std::vector<double> UCoefE(M*(N+1),0);
    std::vector<double> UCoefS(M*(N+1),0);
    std::vector<double> UCoefW(M*(N+1),0);
    std::vector<double> UCoefP(M*(N+1),0);
    std::vector<double> dxU(N+1,dx);
    dxU[0] = dx/2;
    dxU[N] = dx/2;//lets just do things right
    std::vector<double> dyU(M,dy);

    std::vector<double> UxPosition(N+1,0);
    std::vector<double> UyPosition(M,L-dy/2);
    UxPosition[1] = UxPosition[0]+dxU[0]+dxU[1]/2;
    getCoefs(UCoefN,UCoefE,UCoefS,UCoefW,UCoefP,M,N+1,dxU,UxPosition,dyU,UyPosition);
    //En principi tot el que hi ha per sobre d'aqui va be. Comprobat exactament en una malla N=3, M=4.


    //We will talk about the matrix for the horizontal velocity, MatU, to explain the idea.
    //Later on, we will treat the nodes that touch the edges of the material separately, as we know
    //that velocity is 0 there, at the same time, we need a way to treat the other edge nodes that
    //aren't placed at the edges of the material, as they have a single virtual neighbour outside the
    //material, with again, velocity 0. So the extra 2 nodes will be this virtual velocity = 0.
    std::vector<std::vector<double>> MatU(M+2, std::vector<double>(N+3, 0));   //M+2 Rows, N+3 Columns
    std::vector<std::vector<double>> MatV(M+3, std::vector<double>(N+2, 0));

    //previous timestep velocities
    std::vector<std::vector<double>> RU(M+2, std::vector<double>(N+3, 0));   //M+2 Rows, N+3 Columns
    std::vector<std::vector<double>> RV(M+3, std::vector<double>(N+2, 0));   
    std::vector<std::vector<double>> MatPreU(M+2, std::vector<double>(N+3, 0));   //M+2 Rows, N+3 Columns
    std::vector<std::vector<double>> MatPreV(M+3, std::vector<double>(N+2, 0));   
    

    //predictor velocity matrices
    std::vector<std::vector<double>> PredU(M+2, std::vector<double>(N+3, 0));    //M+2 rows, N+3 columns
    std::vector<std::vector<double>> PredV(M+3, std::vector<double>(N+2, 0)); 

    //Pressure matrix and copy matrix for Gauss-Seidel
    //two more rows and columns for the extra node equal to 0 for the boundary nodes because of dP/dn = 0.
    std::vector<std::vector<double>> Pressure(M+2, std::vector<double>(N+2, 1));
    //temperature matrices
    //Due to the similarities between a particular equation in the energy equation we will also employ
    //two meshes for the temperature.
    std::vector<std::vector<double>> Temp(M+2, std::vector<double>(N+2,0));//M+2 rows 
    std::vector<std::vector<double>> nuTemp(M+2, std::vector<double>(N+2,0));//because I'm doing temperature explicitly

    for(int i = 1; i < M+2; i++){
        Temp[i][0] = 1; 
        //Temp[i][N+1] = 0;
        nuTemp[i][0] = 1;
        //nuTemp[i][N+1] = 0;
    }
    auto t1 = high_resolution_clock::now();




    do{

        

        //Step 1//
        //Compute the predictor velocity matrices to use afterwards//
        //Aqui canvia el primer step al afegir temperatura pel boussinesq term
        //i tambe interessa conservar que div(v^p) = dt/rho * nabla^2 P^n+1, en plan mantenir el step 2 igual
        //tambe mante el step 3 igual

        //si no m'equivoco, com al principi totes les velocitats son 0, no cal que calculi primer
        //RU ni RV, perque son 0 igualment, i ja les he inicialitzat a 0.
        
        PredUfill(M,N, MatU, MatV, PredU, RU, rho, dxU, dyU,dt,mu, UCoefP);
        PredVfill(M,N, MatU, MatV, PredV, RV, Temp, nuTemp, dt, beta, g, rho, dxV, dyV, mu, VCoefP);
        

        //Step 2//
        //Gauss-Seidel to solve for the pressure at each node//
        bool B = 1;

        GaussSeidel(M,N,dy,dx,rho,dt,Pressure,PredU,PredV,maxiter,Omega,epsilon,StationaryError,B,PressureCoefP
        ,PressureCoefN,PressureCoefE,PressureCoefS,PressureCoefW,TSteps);
        
        if(TSteps%20==0){
            //ErrorPrint(Pressure, M, N, rho, dx, dt, PredU, PredV, PressureError, q,k,StationaryError);
            StationaryError = 0;
        }
        //Step 3//
        //Energy equation, temperature at next timestep//

        TempChange(Temp,N,M,MatV,MatU,nuTemp,dt,lambda,dy,dx,rho,cp,StationaryError);

        //Step 4//
        //Velocity at next time step//

        //saving whats about to be the previous timestep into the matrix.
        vmax = 0;
        umax = 0;
        MatPreU = MatU;
        MatPreV = MatV;

        time += dt;//el nou dt es calcula a la funcio NewVelocity i hem de sumar el que hem fet servir aqui
        NewVelocity(MatV,MatU,PredU,PredV,Vmax,vmax,Umax,umax,k,dt,M,N,rho,Pressure,L,TSteps,StationaryError
                    ,MatPreU,MatPreV);

        //std::cout << "k: " << k << " vmax: " << vmax << " umax: " << umax << std::endl;
        if(k%200 == 0){
            std::cout << "Pressure at 5,5: " << Pressure[5][5] << std::endl;
            double Psum = 0;
            for(int i=0;i<M+1;i++){
                for(int j=0;j<N+1;j++){
                    Psum += Pressure[i][j];
                }
            }
            std::cout << "Pressure Average: " << Psum/((M+1)*(N+1)) << std::endl;
        }

        
        // if(StationaryError < StationaryEpsilon && k > 1000){
        //     std::cout << "Stationary state reached. It took: " << k*dt << " seconds to reach it." << std::endl;
        //     break;
        // }
        TSteps++;
        if(TSteps%100){
            std::cout << "Time steps elapsed: " << TSteps << std::endl;
        }

    }while(StationaryError > StationaryEpsilon && time < 10); 

    //Temp = nuTemp;//cal fer aixo al posar el Temp = nuTemp abans del loop aixi que encara li queda
                    //la ultima actualitzacio a Temp
                    // veient el que ve despres ho trec i poso 
                    // simplement nuTemp en lloc de Temp


    


    //computing the flux thing//
    double Sum = 1; //suma telescopica hauria de cancelarse tot per molt malament q estigui
    for(int i = 1; i < M+1; i++){
        for(int j = 1; j < N+1; j++){
            Sum += nuTemp[i][j]*avg(MatU[i][j],MatU[i+1][j])*dx*dy;
        }
    }

    writeInnerMatrixToFile(MatU, "MatU.txt");
    writeInnerMatrixToFile(MatV, "MatV.txt");
    writeInnerMatrixToFile(Pressure, "Pressure.txt");
    write_centralcolumn(MatU,N,dx);
    write_centralfile(MatV,N,dx);
    //write_full_matrix_to_file(UV);
    write_full_matrix_to_fileTemp(nuTemp);
    std::cout << "Matrix UV written to 'UV.txt'" << std::endl;
    std::cout << "Average Nusselt number: " << Sum << std::endl;
    std::cout << "Maximum U velocity is " << Umax << " at height " << I << std::endl;
    std::cout << "Maximum V velocity is " << Vmax << " at length " << J << std::endl;

    Vmax = 0;
    Umax = 0;
    for(int i = 1; i < N+1; i++){
        if(MatV[1+floor(M/2)][i] > Vmax){
            Vmax = MatV[floor(M/2)][i];
            J = (double)(i-0.5)*dx;
        }
    }
    for(int i = 1;i< M+1; i++){
        if(MatU[i][1+floor(N/2)] > Umax){
            Umax = MatU[i][floor(N/2)];
            I = L-(double)(i-0.5)*dx;
        }
    }
    std::cout << "Maximum U velocity with better method is " << Umax << " at height " << I << std::endl;
    std::cout << "Maximum V velocity with better method is " << Vmax << " at length " << J << std::endl;
    auto t5 = high_resolution_clock::now();
    std::cout << "The entire program took " << duration_cast<seconds>(t5 - t1).count() << " s\n";

    return 0;
}

