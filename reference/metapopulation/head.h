#pragma once
#define _CRT_SECURE_NO_WARNINGS // Esto es para que printf no de problemas
#include <stdio.h>
#include <stdlib.h>
//#include <direct.h> 
#include <unistd.h> // CAMBIO: Este es de Mac/Linux XD, comentadlo y descomentad lo de arriba.
#include <sys/stat.h>
#include <sys/types.h>

#include <time.h>
#include <stdarg.h>
#include <stdbool.h>
#include <math.h>
// VARIABLES GLOBALES Y CONSTANTES

#define N_POP 34 // numero de metapoblaciones
#define N_dt 1

extern double beta[N_POP];
extern double rho[N_POP];
extern double sigma[N_POP];
extern double b[N_POP];
extern double d[N_POP];
extern double tau[N_POP];

extern double dt;
extern double epsilon;



// FUNCIONES

void initial_conditions(double* B, double* M, double rho_fija, double sigma_fija);
void read_nx_txt(const char* filename, int** Neighbours, double** W, int* Degree);

void write_header_dynamics(FILE* file);
void write_dynamics(double* B, double* M, FILE* file, double t);
void crear_red(int N, int k, int num_args, ...);
void rk4_step_red_generated(double* B, double* M, double dt, int** Neighbours, double** Weights, int* Degree);
void rk4_step_comarcas(double dt, double* B, double* M, double* Wdo);
bool paro(double* r, double* I);

void read_comarcas_txt(const char* filename, double* Mi_0, double* Bi_0, double* b, double* d);
void read_mobility_txt(const char* filename, double* Wdo);
