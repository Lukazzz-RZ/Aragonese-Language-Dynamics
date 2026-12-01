#include "head.h"

void initial_conditions(double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* M0, double* B0, Comarca* mis_comarcas){
	// Fija las condiciones iniciales de cada metapoblacion.

    for (int n = 0; n < N_POP; n++) {
        BJ[n] = porc_J*B0[n];
        MJ[n] = mis_comarcas[n].jovenes-BJ[n];

		BA[n] = porc_A * B0[n];
		MA[n] = mis_comarcas[n].adultos-BA[n];

		BN[n] = porc_N * B0[n];
		MN[n] = mis_comarcas[n].ancianos - BN[n];

        tau[n] = 0.26;

        rhoJ[n] = rhoJesc; // Politicas
        sigmaJ[n] = 0.015; // Transmision social

		rhoA[n] = 0; // Politicas
		sigmaA[n] = 0.015; // Transmision social

		rhoN[n] = 0; // Politicas
		sigmaN[n] = 0.015; // Transmision social 
    }
	BJ[N_POP-1] = 0.0;
	BA[N_POP-1] = 0.0;
	BN[N_POP-1] = 0.0;

	MJ[N_POP-1] = 0.0;
	MA[N_POP-1] = 1351591.0;
	MN[N_POP-1] = 0.0;

	b[N_POP - 1] = 0.0;
	d[N_POP - 1] = 0.0;
	tau[N_POP - 1] = 0.0;
}

void reescalado(double* A, double* P1, double*P2, double* R)
{
	// Reescala el array A multiplicando cada elemento por el factor P1[i]/P2[i].
	for (int i = 0; i < N_POP-1; i++) {
		R[i] = (A[i] + P1[i] + P2[i])/A[i];
	}
}

// CREACION DE LA RED CON PYTHON

void crear_red(int N, int k, int num_args, ...) {
    /*Ejecuta el script Python generate_network.py pasando parámetros por línea de comandos.

        * Parámetros obligatorios :
            * N : número de nodos
            * k : número de enlaces por nodo

        *Parámetros opcionales disponibles en el script Python:
            * "--p_min <float>" : peso mínimo de las aristas(default: 0)
            * "--p_max <float>" : peso máximo de las aristas(default: 1)
            * "--seed <int>" : semilla del generador aleatorio(default: -1 -> aleatorio)
            * "--v_graph <int>" : tipo de red(1: random regular, 2 : ciclo)
            * "--save_fig <int>" : guardar imagen(0: no, 1 : sí)
            * "--show_fig <int>" : mostrar imagen(0: no, 1 : sí)

         NOTA: Añadir parametros opcionales como string. Ejemplo: "--p_min 0.1".
         Num_args es el número de parámetros adicionales que se pasan después de N y k.
    */
    char comando[512];

    // Parte obligatoria del comando
    int offset = snprintf(comando, sizeof(comando),
        "python3 Scripts/generate_network.py --N %d --k %d", N, k);

    if (offset < 0 || offset >= sizeof(comando)) return; // check de overflow

    va_list args;
    va_start(args, num_args);

    // Agrega los argumentos adicionales al comando
    for (int i = 0; i < num_args; i++) {
        const char* param = va_arg(args, char*);
        int written = snprintf(comando + offset, sizeof(comando) - offset, " %s", param);

        // check de overflow
        if (written < 0 || offset + written >= sizeof(comando)) {
            va_end(args);
            return;
        }

        offset += written;
    }

    va_end(args);

    printf("Creando red: %s\n", comando);
    system(comando);
	printf("Red creada con exito.\n");
}



// DINAMICA CON RED DE MOVILIDAD ENTRE COMARCAS

// DINAMICA CON RED DE MOVILIDAD ENTRE COMARCAS

/*

double dBdt_i_comarcas(int i, double* B, double* M, double* Wdo) {
    double mobility = 0.0;

    for (int j = 0; j < N_POP; j++) {
        if (j == i) continue;

        // Wdo[destino * N_POP + origen]
        double entrada = Wdo[i * N_POP + j] * B[j]; // j -> i
        double salida = Wdo[j * N_POP + i] * B[i]; // i -> j

        mobility += entrada - salida;
    }

    beta[i] = rho[i] + sigma[i] * B[i] / (M[i]+B[i]); // Ponerlo dependiendo de i

    return beta[i] * M[i]
        + b[i] * tau[i] * B[i]
        - d[i] * B[i]
        + mobility;
}
*/


double dBJdt_i_comarcas(int i, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo) {

    betaJ[i] = rhoJ[i] + sigmaJ[i] * BJ[i] / (MJ[i] + BJ[i]); // Ponerlo dependiendo de i

    return betaJ[i] * MJ[i]
        + b[i] * tau[i] * BA[i]
        - m * BJ[i];
}

double dBAdt_i_comarcas(int i, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo) {

    double mobility = 0.0; //Habrá que reescalar la movilidad si asumimos que solo se mueven los adultos.

    for (int j = 0; j < N_POP; j++) {
        if (j == i) continue;

        // Wdo[destino * N_POP + origen]
        double entrada = Wdo[i * N_POP + j] * BA[j]; // j -> i
        double salida = Wdo[j * N_POP + i] * BA[i]; // i -> j

        mobility += entrada - salida;
    }

    betaA[i] = rhoA[i] + sigmaA[i] * BA[i] / (MA[i] + BA[i]); // Ponerlo dependiendo de i

    return betaA[i] * MA[i]
        + m * BJ[i]
        - e * BA[i];
}

double dBNdt_i_comarcas(int i, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo) {

    betaN[i] = rhoN[i] + sigmaN[i] * BN[i] / (MN[i] + BN[i]); // Ponerlo dependiendo de i

    return betaN[i] * MN[i]
        + e * BA[i]
		- d[i] * BN[i]; //Aquí también hay que reescalar la tasa de mortalidad , asumiendo que solo mueren los ancianos.
}

/*
double dMdt_i_comarcas(int i, double* B, double* M, double* Wdo) {
    double mobility = 0.0;

    for (int j = 0; j < N_POP; j++) {
        if (j == i) continue;

        // Wdo[destino * N_POP + origen]
        double entrada = Wdo[i * N_POP + j] * M[j]; // j -> i
        double salida = Wdo[j * N_POP + i] * M[i]; // i -> j

        mobility += entrada - salida;
    }
    beta[i] = rho[i] + sigma[i] * B[i] / (M[i]+B[i]); // Ponerlo dependiendo de i

    return -beta[i] * M[i]
        + b[i] * M[i]
        + b[i] * (1.0 - tau[i]) * B[i]
        - d[i] * M[i]
        + mobility;
}
*/


double dMJdt_i_comarcas(int i, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo) {

    betaJ[i] = rhoJ[i] + sigmaJ[i] * BJ[i] / (MJ[i] + BJ[i]); // Ponerlo dependiendo de i

    return -betaJ[i] * MJ[i]
        + b[i] * MA[i]
        + b[i] * (1.0 - tau[i]) * BA[i]
		- m * MJ[i];
}

double dMAdt_i_comarcas(int i, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo) {

    double mobility = 0.0;

    for (int j = 0; j < N_POP; j++) {
        if (j == i) continue;

        // Wdo[destino * N_POP + origen]
        double entrada = Wdo[i * N_POP + j] * MA[j]; // j -> i
        double salida = Wdo[j * N_POP + i] * MA[i]; // i -> j

        mobility += entrada - salida;
    }

    betaA[i] = rhoA[i] + sigmaA[i] * BA[i] / (MA[i] + BA[i]); // Ponerlo dependiendo de i

    return -betaA[i] * MA[i]
        +m* MJ[i]
        -e*MA[i];

}

double dMNdt_i_comarcas(int i, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo) {

    betaN[i] = rhoN[i] + sigmaN[i] * BN[i] / (MN[i] + BN[i]); // Ponerlo dependiendo de i

    return -betaN[i] * MN[i]
        + e * MA[i]
        - d[i] * MN[i];

}

void rk4_step_comarcas(double dt, double* BJ, double* MJ, double* BA, double* MA, double* BN, double* MN, double* Wdo) {
    // No actualizamos el exterior, pero los arrays temporales deben tener tamaño N_POP
    double k1BJ[N_POP], k2BJ[N_POP], k3BJ[N_POP], k4BJ[N_POP];
    double k1MJ[N_POP], k2MJ[N_POP], k3MJ[N_POP], k4MJ[N_POP];

    double k1BA[N_POP], k2BA[N_POP], k3BA[N_POP], k4BA[N_POP];
    double k1MA[N_POP], k2MA[N_POP], k3MA[N_POP], k4MA[N_POP];

    double k1BN[N_POP], k2BN[N_POP], k3BN[N_POP], k4BN[N_POP];
    double k1MN[N_POP], k2MN[N_POP], k3MN[N_POP], k4MN[N_POP];


    double BJ_temp[N_POP];
    double MJ_temp[N_POP];

    double BA_temp[N_POP];
    double MA_temp[N_POP];

    double BN_temp[N_POP];
    double MN_temp[N_POP];

    int ext = N_POP - 1;

    // k1 = f(B, M)
    for (int i = 0; i < ext; i++) {
        k1BJ[i] = dBJdt_i_comarcas(i, BJ, MJ, BA, MA, BN, MN, Wdo);
        k1MJ[i] = dMJdt_i_comarcas(i, BJ, MJ, BA, MA, BN, MN, Wdo);

        k1BA[i] = dBAdt_i_comarcas(i, BJ, MJ, BA, MA, BN, MN, Wdo);
        k1MA[i] = dMAdt_i_comarcas(i, BJ, MJ, BA, MA, BN, MN, Wdo);

        k1BN[i] = dBNdt_i_comarcas(i, BJ, MJ, BA, MA, BN, MN, Wdo);
        k1MN[i] = dMNdt_i_comarcas(i, BJ, MJ, BA, MA, BN, MN, Wdo);

    }

    // Mantener exterior fijo también en el estado temporal
    BJ_temp[ext] = BJ[ext];
    MJ_temp[ext] = MJ[ext];

    BA_temp[ext] = BA[ext];
    MA_temp[ext] = MA[ext];

    BN_temp[ext] = BN[ext];
    MN_temp[ext] = MN[ext];

    // Estado temporal para k2
    for (int i = 0; i < ext; i++) {
        BJ_temp[i] = BJ[i] + 0.5 * dt * k1BJ[i];
        MJ_temp[i] = MJ[i] + 0.5 * dt * k1MJ[i];

        BA_temp[i] = BA[i] + 0.5 * dt * k1BA[i];
        MA_temp[i] = MA[i] + 0.5 * dt * k1MA[i];

        BN_temp[i] = BN[i] + 0.5 * dt * k1BN[i];
        MN_temp[i] = MN[i] + 0.5 * dt * k1MN[i];
    }

    // k2
    for (int i = 0; i < ext; i++) {
        k2BJ[i] = dBJdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);
        k2MJ[i] = dMJdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);

        k2BA[i] = dBAdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);
        k2MA[i] = dMAdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);

        k2BN[i] = dBNdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);
        k2MN[i] = dMNdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);
    }

    BJ_temp[ext] = BJ[ext];
    MJ_temp[ext] = MJ[ext];

    BA_temp[ext] = BA[ext];
    MA_temp[ext] = MA[ext];

    BN_temp[ext] = BN[ext];
    MN_temp[ext] = MN[ext];

    // Estado temporal para k3
    for (int i = 0; i < ext; i++) {
        BJ_temp[i] = BJ[i] + 0.5 * dt * k2BJ[i];
        MJ_temp[i] = MJ[i] + 0.5 * dt * k2MJ[i];

        BA_temp[i] = BA[i] + 0.5 * dt * k2BA[i];
        MA_temp[i] = MA[i] + 0.5 * dt * k2MA[i];

        BN_temp[i] = BN[i] + 0.5 * dt * k2BN[i];
        MN_temp[i] = MN[i] + 0.5 * dt * k2MN[i];
    }

    // k3
    for (int i = 0; i < ext; i++) {
        k3BJ[i] = dBJdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);
        k3MJ[i] = dMJdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);

		k3BA[i] = dBAdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);
		k3MA[i] = dMAdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);

		k3BN[i] = dBNdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);
		k3MN[i] = dMNdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);
    }

    BJ_temp[ext] = BJ[ext];
    MJ_temp[ext] = MJ[ext];

    BA_temp[ext] = BA[ext];
    MA_temp[ext] = MA[ext];

    BN_temp[ext] = BN[ext];
    MN_temp[ext] = MN[ext];

    // Estado temporal para k4
    for (int i = 0; i < ext; i++) {
        BJ_temp[i] = BJ[i] + dt * k3BJ[i];
        MJ_temp[i] = MJ[i] + dt * k3MJ[i];

        BA_temp[i] = BA[i] + dt * k3BA[i];
        MA_temp[i] = MA[i] + dt * k3MA[i];

        BN_temp[i] = BN[i] + dt * k3BN[i];
        MN_temp[i] = MN[i] + dt * k3MN[i];
    }

    // k4
    for (int i = 0; i < ext; i++) {
        k4BJ[i] = dBJdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);
        k4MJ[i] = dMJdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);

        k4BA[i] = dBAdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);
        k4MA[i] = dMAdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);

        k4BN[i] = dBNdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);
        k4MN[i] = dMNdt_i_comarcas(i, BJ_temp, MJ_temp, BA_temp, MA_temp, BN_temp, MN_temp, Wdo);
    }

    // Actualización final: solo comarcas internas, no exterior
    for (int i = 0; i < ext; i++) {
        BJ[i] += (dt / 6.0) *
            (k1BJ[i] + 2.0 * k2BJ[i] + 2.0 * k3BJ[i] + k4BJ[i]);

        MJ[i] += (dt / 6.0) *
            (k1MJ[i] + 2.0 * k2MJ[i] + 2.0 * k3MJ[i] + k4MJ[i]);

        BA[i] += (dt / 6.0) *
            (k1BA[i] + 2.0 * k2BA[i] + 2.0 * k3BA[i] + k4BA[i]);

        MA[i] += (dt / 6.0) *
            (k1MA[i] + 2.0 * k2MA[i] + 2.0 * k3MA[i] + k4MA[i]);

        BN[i] += (dt / 6.0) *
            (k1BN[i] + 2.0 * k2BN[i] + 2.0 * k3BN[i] + k4BN[i]);

        MN[i] += (dt / 6.0) *
            (k1MN[i] + 2.0 * k2MN[i] + 2.0 * k3MN[i] + k4MN[i]);
    }

    // Asegurar exterior fijo
    BJ[ext] = BJ_temp[ext];
    MJ[ext] = MJ_temp[ext];
    BA[ext] = BA_temp[ext];
    MA[ext] = MA_temp[ext];
    BN[ext] = BN_temp[ext];
    MN[ext] = MN_temp[ext];
}


bool paro(double* r, double* I) {
	// Verifica si el sistema ha alcanzado un estado estacionario comparando el cambio en I_i con una tolerancia.
	for (int i = 0; i < N_POP; i++) {
        printf("%f", fabs(I[i] - r[i]));
		if (fabs(I[i] - r[i]) > epsilon) {
			return false; // No ha alcanzado el estado estacionario
		}
	}
	return true; // Ha alcanzado el estado estacionario
}

