#pragma once
#define _CRT_SECURE_NO_WARNINGS // Esto es para que printf no de problemas
#include <stdio.h>
#include <stdlib.h>
//#include <direct.h> 
#include <direct.h> // CAMBIO: Este es de Mac/Linux XD, comentadlo y descomentad lo de arriba.
#include <sys/stat.h>
#include <sys/types.h>

#include <time.h>
#include <stdarg.h>
#include <stdbool.h>
#include <math.h>
// VARIABLES GLOBALES Y CONSTANTES

#define N_POP 34 // numero de metapoblaciones

typedef struct {
	char nombre[100];
	double jovenes;
	double adultos;
	double ancianos;
} Comarca;

extern double betaJ[N_POP]; //Es mejor dejarlo así por si se quiere cambiar la forma funcional
extern double betaA[N_POP];
extern double betaN[N_POP];

extern double rhoJ[N_POP];
extern double sigmaJ[N_POP];
extern double rhoA[N_POP];
extern double sigmaA[N_POP];
extern double rhoN[N_POP];
extern double sigmaN[N_POP];
extern double rhoJesc;

extern double porc_J; // Porcentaje de jóvenes entre los bilingües.
extern double porc_A; // Porcentaje de adultos entre los bilingües.
extern double porc_N; // Porcentaje de ancianos entre los bilingües.
	


extern double m; // Tasa de maduración de jóvenes a adultos
extern double e; // Tasa de envejecimiento de adultos a ancianos


extern double b[N_POP];
extern double d[N_POP];
extern double tau[N_POP];

extern double dt;
extern double epsilon;



// FUNCIONES

void initial_conditions(double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* M0, double* B0, Comarca* mis_comarcas);
void crear_red(int N, int k, int num_args, ...);
double dBJdt_i_comarcas(int i, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo);
double dMJdt_i_comarcas(int i, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo);
double dBAdt_i_comarcas(int i, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo);
double dMAdt_i_comarcas(int i, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo);
double dBNdt_i_comarcas(int i, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo);
double dMNdt_i_comarcas(int i, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo);
void rk4_step_comarcas(double dt, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo);
bool paro(double* r, double* I);

int read_comarca_data(const char* filename, Comarca lista[33]);
void write_header_dynamics(FILE* file);
void write_dynamics(double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, FILE* file, double t);
void read_nx_txt(const char* filename, int** Neighbours, double** W, int* Degree);
void read_comarcas_txt(const char* filename, double* Mi_0, double* Bi_0, double* b, double* d);
void read_mobility_txt(const char* filename, double* Wdo);

void reescalado(double* A, double* P1, double* P2, double* R);


