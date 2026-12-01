#include "head.h"

void initial_conditions(double* B, double* M, double rho_fija, double sigma_fija){
	// Fija las condiciones iniciales de cada metapoblacion.

    for (int n = 0; n < N_POP; n++) {
        M[n] = 1.0;
        B[n] = 0.0;
        tau[n] = 0.26;
        b[n] = 1.0;
        d[n] = 0.0;
        rho[n] = rho_fija; // Politicas
        sigma[n] = sigma_fija; // Transmision social
    }
	M[0] = 0.0;
    B[0] = 1.0;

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

double dBdt_i_red_generated(int i, double* B, double* M, int** Neighbours, double** Weights, int* Degree) {
    
    double mobility = 0.0;
    double sum_wki = 0.0;

    for (int idx = 0; idx < Degree[i]; idx++) {
        int j = Neighbours[i][idx];
        double wij = Weights[i][idx];

        mobility += wij * B[j];
        sum_wki += wij;  // en red no dirigida, sum_k w_ki = sum_k w_ik
    }

    mobility -= sum_wki * B[i]; 
    beta[i] = rho[i] + sigma[i] * B[i] / (M[i]+B[i]); // Ponerlo dependiendo de i

	return beta[i] * M[i] + b[i] * tau[i] * B[i] - d[i] * B[i] + mobility;
}

double dMdt_i_red_generated(int i, double* B, double* M, int** Neighbours, double** Weights, int* Degree) {
    double mobility = 0.0;
    double sum_wki = 0.0;

    for (int idx = 0; idx < Degree[i]; idx++) {
        int j = Neighbours[i][idx];
        double wij = Weights[i][idx];

        mobility += wij * M[j];
        sum_wki += wij;  // en red no dirigida, sum_k w_ki = sum_k w_ik
    }

    mobility -= sum_wki * M[i];

    beta[i] = rho[i] + sigma[i] * B[i] / (M[i]+B[i]); // Ponerlo dependiendo de i

    return -beta[i] * M[i] + b[i]*M[i] + b[i] * (1.0 - tau[i]) * B[i] - d[i] * M[i] + mobility;
}

void rk4_step_red_generated(double* B, double* M, double dt, int** Neighbours, double** Weights, int* Degree) {

    double k1B[N_POP], k2B[N_POP], k3B[N_POP], k4B[N_POP];
    double k1M[N_POP], k2M[N_POP], k3M[N_POP], k4M[N_POP];

    double B_temp[N_POP];
    double M_temp[N_POP];

    // k1 = f(B, M)
    for (int i = 0; i < N_POP; i++) {
        k1B[i] = dBdt_i_red_generated(i, B, M, Neighbours, Weights, Degree);
        k1M[i] = dMdt_i_red_generated(i, B, M, Neighbours, Weights, Degree);
    }

    // Estado temporal para k2: B + dt/2 k1B, M + dt/2 k1M
    for (int i = 0; i < N_POP; i++) {
        B_temp[i] = B[i] + 0.5 * dt * k1B[i];
        M_temp[i] = M[i] + 0.5 * dt * k1M[i];
    }

    // k2 = f(B + dt/2 k1B, M + dt/2 k1M)
    for (int i = 0; i < N_POP; i++) {
        k2B[i] = dBdt_i_red_generated(i, B_temp, M_temp, Neighbours, Weights, Degree);
        k2M[i] = dMdt_i_red_generated(i, B_temp, M_temp, Neighbours, Weights, Degree);
    }

    // Estado temporal para k3: B + dt/2 k2B, M + dt/2 k2M
    for (int i = 0; i < N_POP; i++) {
        B_temp[i] = B[i] + 0.5 * dt * k2B[i];
        M_temp[i] = M[i] + 0.5 * dt * k2M[i];
    }

    // k3 = f(B + dt/2 k2B, M + dt/2 k2M)
    for (int i = 0; i < N_POP; i++) {
        k3B[i] = dBdt_i_red_generated(i, B_temp, M_temp, Neighbours, Weights, Degree);
        k3M[i] = dMdt_i_red_generated(i, B_temp, M_temp, Neighbours, Weights, Degree);
    }

    // Estado temporal para k4: B + dt k3B, M + dt k3M
    for (int i = 0; i < N_POP; i++) {
        B_temp[i] = B[i] + dt * k3B[i];
        M_temp[i] = M[i] + dt * k3M[i];
    }

    // k4 = f(B + dt k3B, M + dt k3M)
    for (int i = 0; i < N_POP; i++) {
        k4B[i] = dBdt_i_red_generated(i, B_temp, M_temp, Neighbours, Weights, Degree);
        k4M[i] = dMdt_i_red_generated(i, B_temp, M_temp, Neighbours, Weights, Degree);
    }

    // Actualización final de B y M
    for (int i = 0; i < N_POP; i++) {
        B[i] += (dt / 6.0) * (
            k1B[i] + 2.0 * k2B[i] + 2.0 * k3B[i] + k4B[i]
            );

        M[i] += (dt / 6.0) * (
            k1M[i] + 2.0 * k2M[i] + 2.0 * k3M[i] + k4M[i]
            );
    }
}

// DINAMICA CON RED DE MOVILIDAD ENTRE COMARCAS

// DINAMICA CON RED DE MOVILIDAD ENTRE COMARCAS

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


void rk4_step_comarcas(double dt, double* B, double* M, double* Wdo) {
    // No actualizamos el exterior, pero los arrays temporales deben tener tamaño N_POP
    double k1B[N_POP], k2B[N_POP], k3B[N_POP], k4B[N_POP];
    double k1M[N_POP], k2M[N_POP], k3M[N_POP], k4M[N_POP];

    double B_temp[N_POP];
    double M_temp[N_POP];

    int ext = N_POP - 1;

    // k1 = f(B, M)
    for (int i = 0; i < ext; i++) {
        k1B[i] = dBdt_i_comarcas(i, B, M, Wdo);
        k1M[i] = dMdt_i_comarcas(i, B, M, Wdo);
    }

    // Mantener exterior fijo también en el estado temporal
    B_temp[ext] = B[ext];
    M_temp[ext] = M[ext];

    // Estado temporal para k2
    for (int i = 0; i < ext; i++) {
        B_temp[i] = B[i] + 0.5 * dt * k1B[i];
        M_temp[i] = M[i] + 0.5 * dt * k1M[i];
    }

    // k2
    for (int i = 0; i < ext; i++) {
        k2B[i] = dBdt_i_comarcas(i, B_temp, M_temp, Wdo);
        k2M[i] = dMdt_i_comarcas(i, B_temp, M_temp, Wdo);
    }

    B_temp[ext] = B[ext];
    M_temp[ext] = M[ext];

    // Estado temporal para k3
    for (int i = 0; i < ext; i++) {
        B_temp[i] = B[i] + 0.5 * dt * k2B[i];
        M_temp[i] = M[i] + 0.5 * dt * k2M[i];
    }

    // k3
    for (int i = 0; i < ext; i++) {
        k3B[i] = dBdt_i_comarcas(i, B_temp, M_temp, Wdo);
        k3M[i] = dMdt_i_comarcas(i, B_temp, M_temp, Wdo);
    }

    B_temp[ext] = B[ext];
    M_temp[ext] = M[ext];

    // Estado temporal para k4
    for (int i = 0; i < ext; i++) {
        B_temp[i] = B[i] + dt * k3B[i];
        M_temp[i] = M[i] + dt * k3M[i];
    }

    // k4
    for (int i = 0; i < ext; i++) {
        k4B[i] = dBdt_i_comarcas(i, B_temp, M_temp, Wdo);
        k4M[i] = dMdt_i_comarcas(i, B_temp, M_temp, Wdo);
    }

    // Actualización final: solo comarcas internas, no exterior
    for (int i = 0; i < ext; i++) {
        B[i] += (dt / 6.0) *
            (k1B[i] + 2.0 * k2B[i] + 2.0 * k3B[i] + k4B[i]);

        M[i] += (dt / 6.0) *
            (k1M[i] + 2.0 * k2M[i] + 2.0 * k3M[i] + k4M[i]);
    }

    // Asegurar exterior fijo
    B[ext] = B_temp[ext];
    M[ext] = M_temp[ext];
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

