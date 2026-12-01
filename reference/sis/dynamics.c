#include "head.h"

void initial_conditions(double* I){
	// Fija las condiciones iniciales de cada metapoblacion.

    for (int n = 0; n < N_POP; n++) {
        if (n == 0) {
            I[n] = 0.9;  // foco inicial
        }
        else {
            I[n] = 0.0;  // resto sano
        }
    }
}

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

double f_i(int i, double* I) {
	// Calcula la derivada dI_i/dt para la metapoblacion i.

    double mobility = 0.0;
    for (int j = 0; j < N_POP; j++) {
        double lij = 0.0;

        // definir l_ij usando:
        // l_ij = w_ij - delta_ij * sum_k w_ki

        mobility += lij * I[j];
    }

    return beta * I[i] * (N - I[i]) - mu * I[i] + mobility;
}

void rk4_step(double* I, double dt) {
    /*
    * Realiza un paso de integracion usando el metodo de Runge-Kutta 
      de cuarto orden actualizando en paralelo cada metapoblacion.
    */

    double k1[N_POP], k2[N_POP], k3[N_POP], k4[N_POP];
    double I_temp[N_POP];

    for (int i = 0; i < N_POP; i++) {
		k1[i] = f_i(i, I); // k1(i) = f_i(i, I)
    }

    for (int i = 0; i < N_POP; i++) {
        I_temp[i] = I[i] + 0.5 * dt * k1[i];
    }
    for (int i = 0; i < N_POP; i++) {
		k2[i] = f_i(i, I_temp); // k2(i) = f_i(i, I + 0.5 * dt * k1)
    }

    for (int i = 0; i < N_POP; i++) {
        I_temp[i] = I[i] + 0.5 * dt * k2[i];
    }
    for (int i = 0; i < N_POP; i++) {
		k3[i] = f_i(i, I_temp); // k3(i) = f_i(i, I + 0.5 * dt * k2)
    }

    for (int i = 0; i < N_POP; i++) {
        I_temp[i] = I[i] + dt * k3[i];
    }
    for (int i = 0; i < N_POP; i++) {
		k4[i] = f_i(i, I_temp);  // k4(i) = f_i(i, I + dt * k3)
    }

    for (int i = 0; i < N_POP; i++) {
        I[i] += (dt / 6.0) *
			(k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]); // I(t + dt) = I(t) + (dt / 6) * (k1 + 2*k2 + 2*k3 + k4)
    }
}

bool paro(double* r, double* I) {
    // Verifica si el sistema ha alcanzado un estado estacionario comparando el cambio en I_i con una tolerancia.
    for (int i = 0; i < N_POP; i++) {
        // printf("%f", fabs(I[i] - r[i]));
        if (fabs(I[i] - r[i]) > epsilon) {
            return false; // No ha alcanzado el estado estacionario
        }
    }
    return true; // Ha alcanzado el estado estacionario
}

