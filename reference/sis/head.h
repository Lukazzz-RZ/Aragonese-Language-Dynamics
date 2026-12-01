#pragma once
#define _CRT_SECURE_NO_WARNINGS // Esto es para que printf no de problemas
#include <stdio.h>
#include <stdlib.h>
#include <direct.h>
#include <time.h>
#include <stdarg.h>
#include <stdbool.h>
#include <math.h>
// VARIABLES GLOBALES Y CONSTANTES

#define N_POP 1 // numero de metapoblaciones

extern double beta;
extern double mu;
extern double N;
extern double dt;
extern double epsilon;


// FUNCIONES

void initial_conditions(double* I);
double f_i(int i, double* I);
void rk4_step(double* I, double dt);
void read_nx_txt(const char* filename, int** Neighbours, double** W, int* Degree);

void write_header_dynamics(FILE* file);
void write_dynamics(double* I, FILE* file, double t);
void crear_red(int N, int k, int num_args, ...);