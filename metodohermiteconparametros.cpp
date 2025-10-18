#include <iostream>
#include <cmath>
#include <chrono>

//La siguiente función calcula el factorial de un número.
double factorial(int numero){
    double resultado = 1.0;
    for (int i = 1; i <= numero; i++){
        resultado = resultado*(double)(i);
    }
    return resultado;
}

//La siguiente función genera un arreglo de arreglos de los coeficientes de los polinomios de Hermite físicos.
//El valor de int grado_polinomios es igual al grado del polinomio mas grande que se generará.
//Se retornarán los polinomios normalizados.
double** generador_polinomios_Hermite_normalizados(int grado_polinomios){
    double** arreglo_retorno = new double*[grado_polinomios + 1];
    //Se crean los polinomios y se les asignan ceros.
    for (int i = 0; i < grado_polinomios + 1; i++){
        arreglo_retorno[i] = new double[grado_polinomios + 1];
        for (int j = 0; j < grado_polinomios + 1; j++){
            arreglo_retorno[i][j] = 0.0;
        }
    }
    //Se usa la regla de recurrencia para generar los coeficientes.
    arreglo_retorno[0][0] = 1.0;
    for (int i = 1; i < grado_polinomios + 1; i++){
        arreglo_retorno[i][0] = - arreglo_retorno[i-1][1];
        for (int j = 1; j < grado_polinomios; j++){
            arreglo_retorno[i][j] = 2.0*arreglo_retorno[i-1][j-1] - (double)(j+1)*arreglo_retorno[i-1][j+1];
        }
        arreglo_retorno[i][grado_polinomios] = 2.0*arreglo_retorno[i-1][grado_polinomios-1];
    }
    //Se normaliza el polinomio sabiendo que int f_n^2 dx es igual a sqrt(pi)*2^n*n!
    for (int i = 0; i < grado_polinomios + 1; i++){
        double factor_normalizador = 1.0/std::sqrt(std::sqrt(3.1415926535897932384626433832795)*std::exp2((double)(i))*factorial(i));
        for(int j = 0; j < grado_polinomios + 1; j++){
            arreglo_retorno[i][j] = factor_normalizador*arreglo_retorno[i][j];
        }
    }
    return arreglo_retorno;
}

//La siguiente función genera un arreglo con los coeficientes polinomiales resultado de derivar un polinomio
//multiplicado por e^(-x^2/2).
double* derivada_polinomio_con_exponencial(double *polinomio, int grado_polinomio_original){
    //Se crea el polinomio y se le asignan ceros.
    double* arreglo_retorno = new double[grado_polinomio_original + 2];
    for (int i = 0; i < grado_polinomio_original + 2; i++){
        arreglo_retorno[i] = 0.0;
    }
    //Se suma el resultado de derivar la parte x^n.
    for (int i = 1; i < grado_polinomio_original + 1; i++){
        arreglo_retorno[i-1] = arreglo_retorno[i-1] + polinomio[i]*(double)(i);
    }
    //Se suma el resultado de derivar la parte e^(-x^2/2).
    for (int i = 0; i < grado_polinomio_original + 1; i++){
        arreglo_retorno[i+1] = arreglo_retorno[i+1] - polinomio[i];
    }
    return arreglo_retorno;
}

//La siguiente función toma un arreglo de arreglos con los coeficientes de polinomios multiplicados por e^(-x^2/2)
//y devuelve un arreglo de arreglos con los coeficientes de las derivadas.
double** generador_derivadas_polinomios_con_exponencial(double** polinomios, int numero_polinomios, int grado_polinomios_originales){
    double** arreglo_retorno = new double*[numero_polinomios];
    for (int i = 0; i < numero_polinomios; i++){
        arreglo_retorno[i] = derivada_polinomio_con_exponencial(polinomios[i], grado_polinomios_originales);
    }
    return arreglo_retorno;
}

//La siguiente función genera un arreglo con los coeficientes polinomiales resultado de multiplicar dos polinomios.
double* multiplicacion_polinomios(double* polinomio_1, double* polinomio_2, int grado_polinomio_1, int grado_polinomio_2){
    //Se crea el polinomio y se le asignan los ceros.
    int grado_polinomio_resultante = grado_polinomio_1 + grado_polinomio_2;
    double* arreglo_retorno = new double[grado_polinomio_resultante + 1];
    for (int i = 0; i < grado_polinomio_resultante + 1; i++){
        arreglo_retorno[i] = 0.0;
    }
    //Se comienzan a multiplicar los polinomios.
    for (int i = 0; i < grado_polinomio_1 + 1; i++){
        for (int j = 0; j < grado_polinomio_2 + 1; j++){
            arreglo_retorno[i+j] = arreglo_retorno[i+j] + polinomio_1[i]*polinomio_2[j];
        }
    }
    return arreglo_retorno;
}

//La siguiente función toma dos arreglos (del mismo tamaño) de arreglos con los coeficientes de polinomios
//y devuelve un arreglo bidimensional de arreglos con los coeficientes de los polinomios multiplicados entre sí.
double*** generador_multiplicacion_polinomios(double** arreglo_1, double** arreglo_2, int numero_polinomios, int grado_polinomios_arreglo_1, int grado_polinomios_arreglo_2){
    //Se crea el arreglo bidimensional donde se colocarán los polinomios.
    double*** arreglo_retorno = new double**[numero_polinomios];
    for (int i = 0; i < numero_polinomios; i++){
        arreglo_retorno[i] = new double*[numero_polinomios];
    }
    //Se comienzan a multiplicar los polinomios.
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            arreglo_retorno[i][j] = multiplicacion_polinomios(arreglo_1[i], arreglo_2[j], grado_polinomios_arreglo_1, grado_polinomios_arreglo_2);
        }
    }
    return arreglo_retorno;
}

//La siguiente función genera un arreglo con los coeficientes polinomiales resultado
//de multiplicar un polinomio por x.
double* multiplicacion_polinomio_por_x(double* polinomio, int grado_polinomio){
    double* arreglo_retorno = new double[grado_polinomio + 2];
    //Se le asignan ceros al polinomio. Solo es necesario en el primer coeficiente.
    arreglo_retorno[0] = 0.0;
    //Se multiplica el polinomio por x.
    for (int i = 0; i < grado_polinomio + 1; i++){
        arreglo_retorno[i+1] = polinomio[i];
    }
    return arreglo_retorno;
}

//La siguiente función toma un arreglo de arreglos con los coeficientes de polinomios,
//multiplica estos polinomios por x y devuelve otro arreglo de arreglos con los coeficientes de polinomios.
double** generador_multiplicacion_polinomios_por_x(double** polinomios, int numero_polinomios, int grados_polinomios){
    double** arreglo_retorno = new double*[numero_polinomios];
    for (int i = 0; i < numero_polinomios; i++){
        arreglo_retorno[i] = multiplicacion_polinomio_por_x(polinomios[i], grados_polinomios);
    }
    return arreglo_retorno;
}

//La siguiente función toma un polinomio y lo integra con una función peso de la forma e^(-ax^2).
double integrar_polinomio(double* polinomio, double a, int grado_polinomio){
    double resultado = 0.0;
    for (int i = 0; i < grado_polinomio + 1; i = i + 2){
        resultado = resultado + polinomio[i]*factorial(i)/(std::pow(a, ((double)(i)+1.0)/2.0)*std::exp2((double)(i))*factorial(i/2));
    }
    resultado = resultado*std::sqrt(3.1415926535897932384626433832795);
    return resultado;
}

//La siguiente función toma dos arreglos con coeficientes polinomiales, multiplica los polinomios y los
//integra con una función peso de la forma e^(-ax^2).
double multiplicar_polinomios_e_integrar(double* polinomio_1, double* polinomio_2, double a, int grado_polinomio_1, int grado_polinomio_2){
    double *polinomio_resultante = multiplicacion_polinomios(polinomio_1, polinomio_2, grado_polinomio_1, grado_polinomio_2);
    double resultado = integrar_polinomio(polinomio_resultante, a, grado_polinomio_1 + grado_polinomio_2);
    delete[] polinomio_resultante;
    return resultado;
}

//La siguiente función toma dos arreglos (del mismo tamaño) de arreglos con los coeficientes de polinomios
//y devuelve un arreglo bidimensional con el resultado de integrar la multiplicación entre los polinomios con un peso a.
double** generador_integrales_multiplicacion_polinomios(double** polinomios_1, double ** polinomios_2, double a, int numero_polinomios, int grado_polinomios_1, int grado_polinomios_2){
    //Se crea el arreglo donde se guardarán los resultados.
    double** arreglo_retorno = new double*[numero_polinomios];
    for (int i = 0; i < numero_polinomios; i++){
        arreglo_retorno[i] = new double[numero_polinomios];
    }
    //Ahora se rellena el arreglo.
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            arreglo_retorno[i][j] = multiplicar_polinomios_e_integrar(polinomios_1[i], polinomios_2[j], a, grado_polinomios_1, grado_polinomios_2);
        }
    }
    return arreglo_retorno;
}

//La siguiente función toma dos arreglos, el primero bidimensional, de arreglos (del mismo tamaño) con los coeficientes de polinomios
//y devuelve un arreglo tridimensional con el resultado de integrar la multiplicación entre los polinomios con un peso a.
double*** generador_integrales_multiplicacion_polinomios(double ***polinomios_1, double ** polinomios_2, double a, int numero_polinomios, int grado_polinomios_1, int grado_polinomios_2){
    //Se crea el arreglo donde se guardarán los resultados.
    double*** arreglo_retorno = new double**[numero_polinomios];
    //Ahora se rellena el arreglo.
    for (int i = 0; i < numero_polinomios; i++){
        arreglo_retorno[i] = generador_integrales_multiplicacion_polinomios(polinomios_1[i], polinomios_2, a, numero_polinomios, grado_polinomios_1, grado_polinomios_2);
    }
    return arreglo_retorno;
}

//La siguiente función toma una matriz de descomposicion bidimensional y un arreglo bidimensional de arreglos (del mismo tamaño)
//con los coeficientes de polinomios. Y devuelve un arreglo bidimensional de arreglos (del mismo tamaño) con los coeficientes
//de polinomios resultantes de haber multiplicado la matriz de descomposicion por los polinomios.
double** generador_matrices_descomposicion_por_polinomios(double **matriz_descomposicion, double **polinomios, int numero_polinomios, int grado_polinomios){
    //Se crea el arreglo donde se guardarán los resultados y se le asignan ceros.
    double** arreglo_retorno = new double*[numero_polinomios];
    for (int i = 0; i < numero_polinomios; i++){
        arreglo_retorno[i] = new double[grado_polinomios + 1];
        for (int j = 0; j < grado_polinomios + 1; j++){
            arreglo_retorno[i][j] = 0.0;
        }
    }
    //Se comienzan a multiplicar los polinomios por las matrices de descomposicion.
    for (int n = 0; n < numero_polinomios; n++){
        for (int i = 0; i < numero_polinomios; i++){
            //Se suma un polinomio multiplicado por el término matriz(n,i).
            for (int j = 0; j < grado_polinomios + 1; j++){
                arreglo_retorno[n][j] = arreglo_retorno[n][j] + matriz_descomposicion[n][i]*polinomios[i][j];
            }
        }
    }
    return arreglo_retorno;
}

//La siguiente función toma una matriz de descomposicion tridimensional y un arreglo bidimensional de arreglos (del mismo tamaño)
//con los coeficientes de polinomios. Y devuelve un arreglo tridimensional con un arreglo bidimensional de arreglos (del mismo tamaño)
//con los coeficientes de polinomios resultantes de haber multiplicado la matriz de descomposicion por los polinomios.
double*** generador_matrices_descomposicion_por_polinomios(double ***matriz_descomposicion, double **polinomios, int numero_polinomios, int grado_polinomios){
    //Se crea el arreglo donde se guardarán los resultados y se le asignan ceros.
    double*** arreglo_retorno = new double**[numero_polinomios];
    for (int i = 0; i < numero_polinomios; i++){
        arreglo_retorno[i] = new double*[numero_polinomios];
        for (int j = 0; j < numero_polinomios; j++){
            arreglo_retorno[i][j] = new double[grado_polinomios + 1];
            for (int k = 0; k < grado_polinomios + 1; k++){
                arreglo_retorno[i][j][k] = 0.0;
            }
        }
    }
    //Se comienzan a multiplicar los polinomios por las matrices de descomposicion.
    for (int n = 0; n < numero_polinomios; n++){
        for (int m = 0; m < numero_polinomios; m++){
            for (int i = 0; i < numero_polinomios; i++){
                //Se suma un polinomio multiplicado por el término matriz(n,m,i).
                for (int j = 0; j < grado_polinomios + 1; j++){
                    arreglo_retorno[n][m][j] = arreglo_retorno[n][m][j] + matriz_descomposicion[n][m][i]*polinomios[i][j];
                }
            }
        }
    }
    return arreglo_retorno;
}

//La siguiente función toma un arreglo bidimensional (un arreglo de arreglos del mismo tamaño) que representan los coeficientes de los polinomios de los términos a la izquierda de la igualdad en la descomposición en términos de funciones ortogonales,
//toma también un arreglo bidimensional (un arreglo de arreglos del mismo tamaño) que representan los coeficientes de los polinomios resultantes de multiplicar las matrices de descomposición con los polinomios f_n a la derecha de la igualdad
//en la descomposición en términos de funciones ortogonales. Esto se hace dos veces, y con ello se calcula un polinomio bidimensional que representa el resultado de las posibles integrales entre los residuos de dos descomposiciones en términos
//de funciones ortogonales.
double** generador_integrales_multiplicacion_residuos(double **primer_termino_primer_residuo, double **sumatoria_primer_residuo, int grado_polinomios_primer_termino_primer_residuo, int grado_polinomios_sumatoria_primer_residuo, double **primer_termino_segundo_residuo, double **sumatoria_segundo_residuo, int grado_polinomios_primer_termino_segundo_residuo, int grado_polinomios_sumatoria_segundo_residuo, int numero_polinomios){
    double** primer_termino_por_primer_termino = generador_integrales_multiplicacion_polinomios(primer_termino_primer_residuo, primer_termino_segundo_residuo, 1.0, numero_polinomios, grado_polinomios_primer_termino_primer_residuo, grado_polinomios_primer_termino_segundo_residuo);
    double** primer_termino_por_segundo_termino = generador_integrales_multiplicacion_polinomios(primer_termino_primer_residuo, sumatoria_segundo_residuo, 1.0, numero_polinomios, grado_polinomios_primer_termino_primer_residuo, grado_polinomios_sumatoria_segundo_residuo);
    double** segundo_termino_por_primer_termino = generador_integrales_multiplicacion_polinomios(sumatoria_primer_residuo, primer_termino_segundo_residuo, 1.0, numero_polinomios, grado_polinomios_sumatoria_primer_residuo, grado_polinomios_primer_termino_segundo_residuo);
    double** segundo_termino_por_segundo_termino = generador_integrales_multiplicacion_polinomios(sumatoria_primer_residuo, sumatoria_segundo_residuo, 1.0, numero_polinomios, grado_polinomios_sumatoria_primer_residuo, grado_polinomios_sumatoria_segundo_residuo);
    //Se procede a crear el arreglo de retorno.
    double** arreglo_retorno = new double*[numero_polinomios];
    for (int i = 0; i < numero_polinomios; i++){
        arreglo_retorno[i] = new double[numero_polinomios];
        //Se procede a llenar el arreglo de retorno teniendo cuidado con los signos de los distintos términos al despejar los residuos.
        for (int j = 0; j < numero_polinomios; j++){
            arreglo_retorno[i][j] = primer_termino_por_primer_termino[i][j] - primer_termino_por_segundo_termino[i][j] - segundo_termino_por_primer_termino[i][j] + segundo_termino_por_segundo_termino[i][j];
        }
    }
    //Se libera el espacio de memoria de los arreglos de retorno temporales.
    for (int i = 0; i < numero_polinomios; i++){
        delete[] primer_termino_por_primer_termino[i];
        delete[] primer_termino_por_segundo_termino[i];
        delete[] segundo_termino_por_primer_termino[i];
        delete[] segundo_termino_por_segundo_termino[i];
    }
    delete[] primer_termino_por_primer_termino;
    delete[] primer_termino_por_segundo_termino;
    delete[] segundo_termino_por_primer_termino;
    delete[] segundo_termino_por_segundo_termino;
    return arreglo_retorno;
}

//La siguiente función toma un arreglo tridimensional (un arreglo bidimensional de arreglos del mismo tamaño) que representan los coeficientes de los polinomios de los términos a la izquierda de la igualdad en la descomposición en términos de funciones ortogonales,
//toma también un arreglo tridimensional (un arreglo bidimensional de arreglos del mismo tamaño) que representan los coeficientes de los polinomios resultantes de multiplicar las matrices de descomposición con los polinomios f_n a la derecha de la igualdad
//en la descomposición en términos de funciones ortogonales. Toma también un arreglo bidimensional (un arreglo de arreglos del mismo tamaño) que representan los coeficientes de los polinomios de los términos a la izquierda de la igualdad en la descomposición
//en términos de funciones ortogonales, toma también un arreglo bidimensional (un arreglo de arreglos del mismo tamaño) que representan los coeficientes de los polinomios resultantes de multiplicar las matrices de descomposición con los polinomios f_n a la derecha de la igualdad
//en la descomposición en términos de funciones ortogonales. Con ello se calcula un polinomio tridimensional que representa el resultado de las posibles integrales entre los residuos de dos descomposiciones en términos de funciones ortogonales.
//Los primeros dos índices corresponden a la descomposición con dos índices y el tercer índice corresponde a la descomposición con un índice.
double*** generador_integrales_multiplicacion_residuos(double ***primer_termino_primer_residuo, double ***sumatoria_primer_residuo, int grado_polinomios_primer_termino_primer_residuo, int grado_polinomios_sumatoria_primer_residuo, double **primer_termino_segundo_residuo, double **sumatoria_segundo_residuo, int grado_polinomios_primer_termino_segundo_residuo, int grado_polinomios_sumatoria_segundo_residuo, int numero_polinomios){
    double*** primer_termino_por_primer_termino = generador_integrales_multiplicacion_polinomios(primer_termino_primer_residuo, primer_termino_segundo_residuo, 1.5, numero_polinomios, grado_polinomios_primer_termino_primer_residuo, grado_polinomios_primer_termino_segundo_residuo);
    double*** primer_termino_por_segundo_termino = generador_integrales_multiplicacion_polinomios(primer_termino_primer_residuo, sumatoria_segundo_residuo, 1.5, numero_polinomios, grado_polinomios_primer_termino_primer_residuo, grado_polinomios_sumatoria_segundo_residuo);
    double*** segundo_termino_por_primer_termino = generador_integrales_multiplicacion_polinomios(sumatoria_primer_residuo, primer_termino_segundo_residuo, 1.5, numero_polinomios, grado_polinomios_sumatoria_primer_residuo, grado_polinomios_primer_termino_segundo_residuo);
    double*** segundo_termino_por_segundo_termino = generador_integrales_multiplicacion_polinomios(sumatoria_primer_residuo, sumatoria_segundo_residuo, 1.5, numero_polinomios, grado_polinomios_sumatoria_primer_residuo, grado_polinomios_sumatoria_segundo_residuo);
    //Se procede a crear el arreglo de retorno.
    double*** arreglo_retorno = new double**[numero_polinomios];
    for (int i = 0; i < numero_polinomios; i++){
        arreglo_retorno[i] = new double*[numero_polinomios];
        for (int j = 0; j < numero_polinomios; j++){
            arreglo_retorno[i][j] = new double[numero_polinomios];
            //Se procede a llenar el arreglo de retorno teniendo cuidado con los signos de los distintos términos al despejar los residuos.
            for (int k = 0; k < numero_polinomios; k++){
                arreglo_retorno[i][j][k] = primer_termino_por_primer_termino[i][j][k] - primer_termino_por_segundo_termino[i][j][k] - segundo_termino_por_primer_termino[i][j][k] + segundo_termino_por_segundo_termino[i][j][k];
            }
        }
    }
    //Se libera el espacio de memoria de los arreglos de retorno temporales.
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            delete[] primer_termino_por_primer_termino[i][j];
            delete[] primer_termino_por_segundo_termino[i][j];
            delete[] segundo_termino_por_primer_termino[i][j];
            delete[] segundo_termino_por_segundo_termino[i][j];
        }
        delete[] primer_termino_por_primer_termino[i];
        delete[] primer_termino_por_segundo_termino[i];
        delete[] segundo_termino_por_primer_termino[i];
        delete[] segundo_termino_por_segundo_termino[i];
    }
    delete[] primer_termino_por_primer_termino;
    delete[] primer_termino_por_segundo_termino;
    delete[] segundo_termino_por_primer_termino;
    delete[] segundo_termino_por_segundo_termino;
    return arreglo_retorno;
}

//La siguiente función toma los polinomios de Hermite normalizados (que siempre serán necesarios después, por eso son argumentos)
//y devuelve las matrices g, h, p, q, s, k. También regresa las matrices con los residuos multiplicados e integrados.
// Por eso se necesita la estructura de retorno.
struct matrices_descomposicion {
    //Matrices de descomposición.
    double **g;
    double **h;
    double ***k;
    double **p;
    double **q;
    double **s;
    //Matrices con los residuos multiplicados e integrados.
    double** r_gg;
    double** r_pp;
    double** r_gp;
    double** r_gh;
    double** r_gq;
    double** r_gs;
    double*** r_kg;
    double** r_ph;
    double** r_pq;
    double** r_ps;
    double*** r_kp;
};

matrices_descomposicion generador_matrices_descomposicion(double **f, int grado_polinomios){
    //Se calculan todas las funciones (sus coeficientes polinomiales) de las funciones obtenidas
    //a partir de los polinomios de Hermite del físico multiplicados por e^(-x^2/2).
    double** fprima = generador_derivadas_polinomios_con_exponencial(f, grado_polinomios + 1, grado_polinomios);
    double** fprimaprima = generador_derivadas_polinomios_con_exponencial(fprima, grado_polinomios + 1, grado_polinomios + 1);
    double*** fprima_por_fprimaprima = generador_multiplicacion_polinomios(fprima, fprimaprima, grado_polinomios + 1, grado_polinomios + 1, grado_polinomios + 2);
    double** x_por_fprima = generador_multiplicacion_polinomios_por_x(fprima, grado_polinomios + 1, grado_polinomios + 1);
    double** x_por_fprimaprima = generador_multiplicacion_polinomios_por_x(fprimaprima, grado_polinomios + 1, grado_polinomios + 2);
    double** x_cuadrado_por_fprimaprima = generador_multiplicacion_polinomios_por_x(x_por_fprimaprima, grado_polinomios + 1, grado_polinomios + 3);
    //Se calculan todas las matrices de descomposición obtenidas mediante el producto interno.
    double** g = generador_integrales_multiplicacion_polinomios(fprima, f, 1.0, grado_polinomios + 1, grado_polinomios + 1, grado_polinomios);
    double** h = generador_integrales_multiplicacion_polinomios(fprimaprima, f, 1.0, grado_polinomios + 1, grado_polinomios + 2, grado_polinomios);
    double*** k = generador_integrales_multiplicacion_polinomios(fprima_por_fprimaprima, f, 1.5, grado_polinomios + 1, 2*grado_polinomios + 3, grado_polinomios);
    double** p = generador_integrales_multiplicacion_polinomios(x_por_fprima, f, 1.0, grado_polinomios + 1, grado_polinomios + 2, grado_polinomios);
    double** q = generador_integrales_multiplicacion_polinomios(x_por_fprimaprima, f, 1.0, grado_polinomios + 1, grado_polinomios + 3, grado_polinomios);
    double** s = generador_integrales_multiplicacion_polinomios(x_cuadrado_por_fprimaprima, f, 1.0, grado_polinomios + 1, grado_polinomios + 4, grado_polinomios);
    //Se calculan los polinomios de sumatorias.
    double** sum_g = generador_matrices_descomposicion_por_polinomios(g, f, grado_polinomios + 1, grado_polinomios);
    double** sum_h = generador_matrices_descomposicion_por_polinomios(h, f, grado_polinomios + 1, grado_polinomios);
    double*** sum_k = generador_matrices_descomposicion_por_polinomios(k, f, grado_polinomios + 1, grado_polinomios);
    double** sum_p = generador_matrices_descomposicion_por_polinomios(p, f, grado_polinomios + 1, grado_polinomios);
    double** sum_q = generador_matrices_descomposicion_por_polinomios(q, f, grado_polinomios + 1, grado_polinomios);
    double** sum_s = generador_matrices_descomposicion_por_polinomios(s, f, grado_polinomios + 1, grado_polinomios);
    //Ahora se calculan las matrices del producto de los residuos integrados.
    double** r_gg = generador_integrales_multiplicacion_residuos(fprima, sum_g, grado_polinomios + 1, grado_polinomios, fprima, sum_g, grado_polinomios + 1, grado_polinomios, grado_polinomios + 1);
    double** r_pp = generador_integrales_multiplicacion_residuos(x_por_fprima, sum_p, grado_polinomios + 2, grado_polinomios, x_por_fprima, sum_p, grado_polinomios + 2, grado_polinomios, grado_polinomios + 1);
    double** r_gp = generador_integrales_multiplicacion_residuos(fprima, sum_g, grado_polinomios + 1, grado_polinomios, x_por_fprima, sum_p, grado_polinomios + 2, grado_polinomios, grado_polinomios + 1);
    double** r_gh = generador_integrales_multiplicacion_residuos(fprima, sum_g, grado_polinomios + 1, grado_polinomios, fprimaprima, sum_h, grado_polinomios + 2, grado_polinomios, grado_polinomios + 1);
    double** r_gq = generador_integrales_multiplicacion_residuos(fprima, sum_g, grado_polinomios + 1, grado_polinomios, x_por_fprimaprima, sum_q, grado_polinomios + 3, grado_polinomios, grado_polinomios + 1);
    double** r_gs = generador_integrales_multiplicacion_residuos(fprima, sum_g, grado_polinomios + 1, grado_polinomios, x_cuadrado_por_fprimaprima, sum_s, grado_polinomios + 4, grado_polinomios, grado_polinomios + 1);
    double*** r_kg = generador_integrales_multiplicacion_residuos(fprima_por_fprimaprima, sum_k, 2*grado_polinomios + 3, grado_polinomios, fprima, sum_g, grado_polinomios + 1, grado_polinomios, grado_polinomios + 1);
    double** r_ph = generador_integrales_multiplicacion_residuos(x_por_fprima, sum_p, grado_polinomios + 2, grado_polinomios, fprimaprima, sum_h, grado_polinomios + 2, grado_polinomios, grado_polinomios + 1);
    double** r_pq = generador_integrales_multiplicacion_residuos(x_por_fprima, sum_p, grado_polinomios + 2, grado_polinomios, x_por_fprimaprima, sum_q, grado_polinomios + 3, grado_polinomios, grado_polinomios + 1);
    double** r_ps = generador_integrales_multiplicacion_residuos(x_por_fprima, sum_p, grado_polinomios + 2, grado_polinomios, x_cuadrado_por_fprimaprima, sum_s, grado_polinomios + 4, grado_polinomios, grado_polinomios + 1);
    double*** r_kp = generador_integrales_multiplicacion_residuos(fprima_por_fprimaprima, sum_k, 2*grado_polinomios + 3, grado_polinomios, x_por_fprima, sum_p, grado_polinomios + 2, grado_polinomios, grado_polinomios + 1);
    //ATENTOS, SE VIENE CHAPUZ...
//    for (int i = 0; i < grado_polinomios + 1; i++){
//        for (int j = 0; j < grado_polinomios + 1; j++){
//            if (std::abs(g[i][j]) < 1.0e-5){
//                g[i][j] = 0.0;
//            }
//            if (std::abs(h[i][j]) < 1.0e-5){
//                h[i][j] = 0.0;
//            }
//            if (std::abs(p[i][j]) < 1.0e-5){
//                p[i][j] = 0.0;
//            }
//            if (std::abs(q[i][j]) < 1.0e-5){
//                q[i][j] = 0.0;
//            }
//            if (std::abs(s[i][j]) < 1.0e-5){
//                s[i][j] = 0.0;
//            }
//            for (int k_index = 0; k_index < grado_polinomios + 1; k_index++){
//                if (std::abs(k[i][j][k_index]) < 1.0e-5){
//                    k[i][j][k_index] = 0.0;
//                }
//            }
//        }
//    }
    //Se libera el espacio de memoria de las funciones.
    for (int i = 0; i < grado_polinomios + 1; i++){
        delete[] fprima[i];
        delete[] fprimaprima[i];
        for (int j = 0; j < grado_polinomios + 1; j++){
            delete[] fprima_por_fprimaprima[i][j];
        }
        delete[] fprima_por_fprimaprima[i];
        delete[] x_por_fprima[i];
        delete[] x_por_fprimaprima[i];
        delete[] x_cuadrado_por_fprimaprima[i];
    }
    delete[] fprima;
    delete[] fprimaprima;
    delete[] fprima_por_fprimaprima;
    delete[] x_por_fprima;
    delete[] x_por_fprimaprima;
    delete[] x_cuadrado_por_fprimaprima;
    //Se libera el espacio de memoria de las sumatorias.
    for (int i = 0; i < grado_polinomios + 1; i++){
        delete[] sum_g[i];
        delete[] sum_h[i];
        for (int j = 0; j < grado_polinomios + 1; j++){
            delete[] sum_k[i][j];
        }
        delete[] sum_k[i];
        delete[] sum_p[i];
        delete[] sum_q[i];
        delete[] sum_s[i];
    }
    delete[] sum_g;
    delete[] sum_h;
    delete[] sum_k;
    delete[] sum_p;
    delete[] sum_q;
    delete[] sum_s;
    //Se genera la estructura de retorno.
    matrices_descomposicion estructura_retorno;
    estructura_retorno.g = g;
    estructura_retorno.h = h;
    estructura_retorno.k = k;
    estructura_retorno.p = p;
    estructura_retorno.q = q;
    estructura_retorno.s = s;
    estructura_retorno.r_gg = r_gg;
    estructura_retorno.r_gh = r_gh;
    estructura_retorno.r_gp = r_gp;
    estructura_retorno.r_gq = r_gq;
    estructura_retorno.r_gs = r_gs;
    estructura_retorno.r_kg = r_kg;
    estructura_retorno.r_kp = r_kp;
    estructura_retorno.r_ph = r_ph;
    estructura_retorno.r_pp = r_pp;
    estructura_retorno.r_pq = r_pq;
    estructura_retorno.r_ps = r_ps;
    return estructura_retorno;
}

//La siguiente función toma un arreglo con los valores [A, dA/dt, B, dB/dt, mu, alpha, dmudt, dalphadt], una instancia de matrices de descomposición,
//el grado del polinomio, las constantes k, T_0, lambda, dmu/dt y dalpha/dt y devuelve las derivadas del arreglo.
double* funcion_EDO(double* valores, matrices_descomposicion instancia_matrices_descomposicion, int grado_polinomios, double k_const, double T_0, double lambda){
    //Se separan los valores de entrada.
    int numero_polinomios = grado_polinomios + 1;
    double* A = new double[numero_polinomios];
    double* dAdt = new double[numero_polinomios];
    double* B = new double[numero_polinomios];
    double* dBdt = new double[numero_polinomios];
    for (int i = 0; i < numero_polinomios; i++){
        A[i] = valores[i];
        dAdt[i] = valores[i + numero_polinomios];
        B[i] = valores[i + 2*numero_polinomios];
        dBdt[i] = valores[i + 3*numero_polinomios];
    }
    double mu = valores[4*numero_polinomios];
    double alpha = valores[1 + 4*numero_polinomios];
    double dmudt = valores[2 + 4*numero_polinomios];
    double dalphadt = valores[3 + 4*numero_polinomios];
    //Se descargan los valores de las matrices de descomposición.
    double** g = instancia_matrices_descomposicion.g;
    double** h = instancia_matrices_descomposicion.h;
    double*** k = instancia_matrices_descomposicion.k;
    double** p = instancia_matrices_descomposicion.p;
    double** q = instancia_matrices_descomposicion.q;
    double** s = instancia_matrices_descomposicion.s;
    //Se descargan los valores de las matrices de los residuos integrados.
    double** r_gg = instancia_matrices_descomposicion.r_gg;
    double** r_pp = instancia_matrices_descomposicion.r_pp;
    double** r_gp = instancia_matrices_descomposicion.r_gp;
    double** r_gh = instancia_matrices_descomposicion.r_gh;
    double** r_gq = instancia_matrices_descomposicion.r_gq;
    double** r_gs = instancia_matrices_descomposicion.r_gs;
    double*** r_kg = instancia_matrices_descomposicion.r_kg;
    double** r_ph = instancia_matrices_descomposicion.r_ph;
    double** r_pq = instancia_matrices_descomposicion.r_pq;
    double** r_ps = instancia_matrices_descomposicion.r_ps;
    double*** r_kp = instancia_matrices_descomposicion.r_kp;
    //Se comienzan a realizar los cálculos para minimizar el polinomio de error de residuos por medio
    //del cálculo de las segundas derivadas de mu y alpha.
    //Se calcula la integral de a1^2.
    double temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_gg[i][j];
        }
    }
    double integral_a1_cuadrado = alpha*temp_escalar;
    //Se calcula la integral de b1^2.
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_pp[i][j];
        }
    }
    double integral_b1_cuadrado = temp_escalar/(alpha*alpha*alpha);
    //Se calcula la integral de a1b1.
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_gp[i][j];
        }
    }
    double integral_a1_b1 = -temp_escalar/alpha;
    //Se calcula la integral de a1c1.
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*dAdt[j]*r_gg[i][j];
        }
    }
    double integral_a1_c1 = 2*dmudt*alpha*temp_escalar;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*dAdt[j]*r_gp[i][j];
        }
    }
    integral_a1_c1 = integral_a1_c1 - 2*dalphadt*temp_escalar/alpha;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_gg[i][j];
        }
    }
    integral_a1_c1 = integral_a1_c1 + 2*dmudt*dalphadt*temp_escalar;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_gh[i][j];
        }
    }
    integral_a1_c1 = integral_a1_c1 - dmudt*dmudt*alpha*alpha*temp_escalar;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_gq[i][j];
        }
    }
    integral_a1_c1 = integral_a1_c1 + 2*dmudt*dalphadt*temp_escalar;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_gs[i][j];
        }
    }
    integral_a1_c1 = integral_a1_c1 - dalphadt*dalphadt*temp_escalar/(alpha*alpha);
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_gh[i][j];
        }
    }
    integral_a1_c1 = integral_a1_c1 + k_const*alpha*alpha*temp_escalar/lambda;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            for (int k = 0; k < numero_polinomios; k++){
                temp_escalar = temp_escalar + A[i]*B[j]*B[k]*r_kg[j][k][i];
            }
        }
    }
    integral_a1_c1 = integral_a1_c1 - (T_0 - k_const)*alpha*alpha*alpha*temp_escalar/lambda;
    //Se calcula la integral de b1c1.
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + dAdt[i]*A[j]*r_gp[i][j];
        }
    }
    double integral_b1_c1 = - 2*dmudt*temp_escalar/alpha;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*dAdt[j]*r_pp[i][j];
        }
    }
    integral_b1_c1 = integral_b1_c1 + 2*dalphadt*temp_escalar/(alpha*alpha*alpha);
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_gp[i][j];
        }
    }
    integral_b1_c1 = integral_b1_c1 - 2*dmudt*dalphadt*temp_escalar/(alpha*alpha);
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_ph[i][j];
        }
    }
    integral_b1_c1 = integral_b1_c1 + dmudt*dmudt*temp_escalar;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_pq[i][j];
        }
    }
    integral_b1_c1 = integral_b1_c1 - 2*dmudt*dalphadt*temp_escalar/(alpha*alpha);
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_ps[i][j];
        }
    }
    integral_b1_c1 = integral_b1_c1 + dalphadt*dalphadt*temp_escalar/(alpha*alpha*alpha*alpha);
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + A[i]*A[j]*r_ph[i][j];
        }
    }
    integral_b1_c1 = integral_b1_c1 - k_const*temp_escalar/lambda;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            for (int k = 0; k < numero_polinomios; k++){
                temp_escalar = temp_escalar + A[i]*B[j]*B[k]*r_kp[j][k][i];
            }
        }
    }
    integral_b1_c1 = integral_b1_c1 + (T_0 - k_const)*alpha*temp_escalar/lambda;
    //Se calcula la integral de a2^2.
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_gg[i][j];
        }
    }
    double integral_a2_cuadrado = alpha*temp_escalar;
    //Se calcula la integral de b2^2.
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_pp[i][j];
        }
    }
    double integral_b2_cuadrado = temp_escalar/(alpha*alpha*alpha);
    //Se calcula la integral de a2b2.
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_gp[i][j];
        }
    }
    double integral_a2_b2 = -temp_escalar/alpha;
    //Se calcula la integral de a2c2.
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*dBdt[j]*r_gg[i][j];
        }
    }
    double integral_a2_c2 = 2*dmudt*alpha*temp_escalar;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*dBdt[j]*r_gp[i][j];
        }
    }
    integral_a2_c2 = integral_a2_c2 - 2*dalphadt*temp_escalar/alpha;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_gg[i][j];
        }
    }
    integral_a2_c2 = integral_a2_c2 + 2*dmudt*dalphadt*temp_escalar;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_gh[i][j];
        }
    }
    integral_a2_c2 = integral_a2_c2 - dmudt*dmudt*alpha*alpha*temp_escalar;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_gq[i][j];
        }
    }
    integral_a2_c2 = integral_a2_c2 + 2*dmudt*dalphadt*temp_escalar;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_gs[i][j];
        }
    }
    integral_a2_c2 = integral_a2_c2 - dalphadt*dalphadt*temp_escalar/(alpha*alpha);
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_gh[i][j];
        }
    }
    integral_a2_c2 = integral_a2_c2 + T_0*alpha*alpha*temp_escalar/lambda;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            for (int k = 0; k < numero_polinomios; k++){
                temp_escalar = temp_escalar + B[i]*(A[j]*B[k] + B[j]*A[k])*r_kg[j][k][i];
            }
        }
    }
    integral_a2_c2 = integral_a2_c2 - (T_0 - k_const)*alpha*alpha*alpha*temp_escalar/lambda;
    //Se calcula la integral de b2c2.
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + dBdt[i]*B[j]*r_gp[i][j];
        }
    }
    double integral_b2_c2 = - 2*dmudt*temp_escalar/alpha;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*dBdt[j]*r_pp[i][j];
        }
    }
    integral_b2_c2 = integral_b2_c2 + 2*dalphadt*temp_escalar/(alpha*alpha*alpha);
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_gp[i][j];
        }
    }
    integral_b2_c2 = integral_b2_c2 - 2*dmudt*dalphadt*temp_escalar/(alpha*alpha);
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_ph[i][j];
        }
    }
    integral_b2_c2 = integral_b2_c2 + dmudt*dmudt*temp_escalar;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_pq[i][j];
        }
    }
    integral_b2_c2 = integral_b2_c2 - 2*dmudt*dalphadt*temp_escalar/(alpha*alpha);
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_ps[i][j];
        }
    }
    integral_b2_c2 = integral_b2_c2 + dalphadt*dalphadt*temp_escalar/(alpha*alpha*alpha*alpha);
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            temp_escalar = temp_escalar + B[i]*B[j]*r_ph[i][j];
        }
    }
    integral_b2_c2 = integral_b2_c2 - T_0*temp_escalar/lambda;
    temp_escalar = 0.0;
    for (int i = 0; i < numero_polinomios; i++){
        for (int j = 0; j < numero_polinomios; j++){
            for (int k = 0; k < numero_polinomios; k++){
                temp_escalar = temp_escalar + B[i]*(A[j]*B[k] + B[j]*A[k])*r_kp[j][k][i];
            }
        }
    }
    integral_b2_c2 = integral_b2_c2 + (T_0 - k_const)*alpha*temp_escalar/lambda;
    //Ahora, calcularemos el nuevo valor de d2mudt2 y d2alphadt2 minimizando el polinomio de error.
    //M11, M12, M21 y M22 representan los coeficientes de la matriz que al multiplicarse por el vector [d2mudt2,d2alphadt2]
    //y sumarse el vector [V1, V2] dan como resultado el gradiente del polinomio de error.
    double M11 = 2*(integral_a1_cuadrado + integral_a2_cuadrado);
    double M12 = 2*(integral_a1_b1 + integral_a2_b2);
    double M21 = 2*(integral_a1_b1 + integral_a2_b2);
    double M22 = 2*(integral_b1_cuadrado + integral_b2_cuadrado);
    double V1 = 2*(integral_a1_c1 + integral_a2_c2);
    double V2 = 2*(integral_b1_c1 + integral_b2_c2);
    //Se calculan los determinantes del sistema y de cada una de las incognitas para el caso en el que el gradiente es cero.
    double detM = M11*M22-M21*M12;
    double detmu = (-V1)*M22-(-V2)*M12;
    double detalpha = M11*(-V2)-M21*(-V1);
    double d2mudt2 = detmu/detM;
    double d2alphadt2 = detalpha/detM;
    if (std::abs(detM)<1e-15){
        d2mudt2 = 0.0;
        d2alphadt2 = 0.0;
    }
    //std::cout << "detM: " << detM <<std::endl;
    //std::cout << "d2mudt2: " << d2mudt2 <<std::endl;
    //std::cout << "d2alphadt2: " << d2alphadt2 <<std::endl;
    //Se comenzará a evaluar lo necesario para calcular d2Adt2.
    double* d2Adt2 = new double[numero_polinomios];
    double* temp = new double[numero_polinomios];
    //Se almacena en temp el término a multiplicar por g.
    for (int i = 0; i < numero_polinomios; i++){
        temp[i] = 2.0*dmudt*alpha*dAdt[i] + (d2mudt2*alpha + 2.0*dmudt*dalphadt)*A[i];
    }
    //Se realiza la primera sumatoria.
    for (int n = 0; n < numero_polinomios; n++){
        double temp_escalar = 0.0;
        for (int i = 0; i < numero_polinomios; i++){
            temp_escalar = temp_escalar + temp[i]*g[i][n];
        }
        d2Adt2[n] = temp_escalar;
    }
    //Se realiza la segunda sumatoria.
    double temp_factor = alpha*alpha*(k_const/lambda - dmudt*dmudt);
    for (int n = 0; n < numero_polinomios; n++){
        double temp_escalar = 0.0;
        for (int i = 0; i < numero_polinomios; i++){
            temp_escalar = temp_escalar + A[i]*h[i][n];
        }
        d2Adt2[n] = d2Adt2[n] + temp_factor*temp_escalar;
    }
    //Se realiza la tercera sumatoria.
    temp_factor = - (T_0 - k_const)*alpha*alpha*alpha/lambda;
    for (int n = 0; n < numero_polinomios; n++){
        double temp_escalar = 0.0;
        for (int i = 0; i < numero_polinomios; i++){
            for (int j = 0; j < numero_polinomios; j++){
                temp_escalar = temp_escalar + B[i]*B[j]*k[i][j][n];
            }
        }
        d2Adt2[n] = d2Adt2[n] + temp_factor*temp_escalar;
    }
    //Se almacena en temp el término a multiplicar por p.
    for (int i = 0; i < numero_polinomios; i++){
        temp[i] = d2alphadt2*A[i] + 2.0*dalphadt*dAdt[i];
    }
    //Se realiza la cuarta sumatoria.
    temp_factor = - 1.0/alpha;
    for (int n = 0; n < numero_polinomios; n++){
        double temp_escalar = 0.0;
        for (int i = 0; i < numero_polinomios; i++){
            temp_escalar = temp_escalar + temp[i]*p[i][n];
        }
        d2Adt2[n] = d2Adt2[n] + temp_factor*temp_escalar;
    }
    //Se realiza la quinta sumatoria.
    temp_factor = 2.0*dmudt*dalphadt;
    for (int n = 0; n < numero_polinomios; n++){
        double temp_escalar = 0.0;
        for (int i = 0; i < numero_polinomios; i++){
            temp_escalar = temp_escalar + A[i]*q[i][n];
        }
        d2Adt2[n] = d2Adt2[n] + temp_factor*temp_escalar;
    }
    //Se realiza la sexta sumatoria.
    temp_factor = - dalphadt*dalphadt/(alpha*alpha);
    for (int n = 0; n < numero_polinomios; n++){
        double temp_escalar = 0.0;
        for (int i = 0; i < numero_polinomios; i++){
            temp_escalar = temp_escalar + A[i]*s[i][n];
        }
        d2Adt2[n] = d2Adt2[n] + temp_factor*temp_escalar;
    }
    //Se evalua d2Bdt2:
    double* d2Bdt2 = new double[numero_polinomios];
    //Se almacena en temp el término a multiplicar por g.
    for (int i = 0; i < numero_polinomios; i++){
        temp[i] = 2.0*dmudt*alpha*dBdt[i] + (d2mudt2*alpha + 2.0*dmudt*dalphadt)*B[i];
    }
    //Se realiza la primera sumatoria.
    for (int n = 0; n < numero_polinomios; n++){
        double temp_escalar = 0.0;
        for (int i = 0; i < numero_polinomios; i++){
            temp_escalar = temp_escalar + temp[i]*g[i][n];
        }
        d2Bdt2[n] = temp_escalar;
    }
    //Se realiza la segunda sumatoria.
    temp_factor = alpha*alpha*(T_0/lambda - dmudt*dmudt);
    for (int n = 0; n < numero_polinomios; n++){
        double temp_escalar = 0.0;
        for (int i = 0; i < numero_polinomios; i++){
            temp_escalar = temp_escalar + B[i]*h[i][n];
        }
        d2Bdt2[n] = d2Bdt2[n] + temp_factor*temp_escalar;
    }
    //Se realiza la tercera sumatoria.
    temp_factor = - (T_0 - k_const)*alpha*alpha*alpha/lambda;
    for (int n = 0; n < numero_polinomios; n++){
        double temp_escalar = 0.0;
        for (int i = 0; i < numero_polinomios; i++){
            for (int j = 0; j < numero_polinomios; j++){
                temp_escalar = temp_escalar + (A[i]*B[j] + B[i]*A[j])*k[i][j][n];
            }
        }
        d2Bdt2[n] = d2Bdt2[n] + temp_factor*temp_escalar;
    }
    //Se almacena en temp el término a multiplicar por p.
    for (int i = 0; i < numero_polinomios; i++){
        temp[i] = d2alphadt2*B[i] + 2.0*dalphadt*dBdt[i];
    }
    //Se realiza la cuarta sumatoria.
    temp_factor = - 1.0/alpha;
    for (int n = 0; n < numero_polinomios; n++){
        double temp_escalar = 0.0;
        for (int i = 0; i < numero_polinomios; i++){
            temp_escalar = temp_escalar + temp[i]*p[i][n];
        }
        d2Bdt2[n] = d2Bdt2[n] + temp_factor*temp_escalar;
    }
    //Se realiza la quinta sumatoria.
    temp_factor = 2.0*dmudt*dalphadt;
    for (int n = 0; n < numero_polinomios; n++){
        double temp_escalar = 0.0;
        for (int i = 0; i < numero_polinomios; i++){
            temp_escalar = temp_escalar + B[i]*q[i][n];
        }
        d2Bdt2[n] = d2Bdt2[n] + temp_factor*temp_escalar;
    }
    //Se realiza la sexta sumatoria.
    temp_factor = - dalphadt*dalphadt/(alpha*alpha);
    for (int n = 0; n < numero_polinomios; n++){
        double temp_escalar = 0.0;
        for (int i = 0; i < numero_polinomios; i++){
            temp_escalar = temp_escalar + B[i]*s[i][n];
        }
        d2Bdt2[n] = d2Bdt2[n] + temp_factor*temp_escalar;
    }
    //Se crea y rellena el arreglo de retorno.
    double* arreglo_retorno = new double[4 + 4*numero_polinomios];
    for (int i = 0; i < numero_polinomios; i++){
        arreglo_retorno[i] = dAdt[i];
        arreglo_retorno[i + numero_polinomios] = d2Adt2[i];
        arreglo_retorno[i + 2*numero_polinomios] = dBdt[i];
        arreglo_retorno[i + 3*numero_polinomios] = d2Bdt2[i];
    }
    arreglo_retorno[4*numero_polinomios] = dmudt;
    arreglo_retorno[1 + 4*numero_polinomios] = dalphadt;
    arreglo_retorno[2 + 4*numero_polinomios] = d2mudt2;
    arreglo_retorno[3 + 4*numero_polinomios] = d2alphadt2;
    //Se eliminan los arreglos creados en la función.
    delete[] A;
    delete[] dAdt;
    delete[] B;
    delete[] dBdt;
    delete[] d2Adt2;
    delete[] d2Bdt2;
    delete[] temp;
    return arreglo_retorno;
}

//La siguiente función evalúa un polinomio en un punto.
double evaluacion_polinomio(double* polinomio, double valor, int grado_polinomio){
    double resultado = 0.0;
    for (int i = 0; i < grado_polinomio + 1; i++){
        resultado = resultado + polinomio[i]*std::pow(valor, (double)(i));
    }
    return resultado;
}

int main()
{
    //Se comienza el proceso para medir el tiempo de ejecucion.
    using std::chrono::high_resolution_clock;
    using std::chrono::duration_cast;
    using std::chrono::duration;
    using std::chrono::milliseconds;
    auto t1 = high_resolution_clock::now();
    for (int repeticiones = 0; repeticiones < 10; repeticiones++){
    //Constantes y valores iniciales.
    double k_const = 1.1;
    double lambda = 10.0;
    double T_0 = 1.0;
    double mu_inicial = 10.0;
    double alpha_inicial = 1.0;
    double dmudt_inicial = 0.316227766;
    double dalphadt_inicial = 0.0;
    double tiempo_total = 100.0;
    int grado_polinomios = 10; //10 es el máximo estable en ft. 27 es el máximo estable en db. 31 es el máximo estable en lg db. Todos con 1000.
    int numero_subdivisiones_tiempo = 1000;
    double paso_temporal = tiempo_total/(double)(numero_subdivisiones_tiempo);
    //Se generan las funciones f_n y las matrices de descomposición necesarias para el RK4.
    double** f = generador_polinomios_Hermite_normalizados(grado_polinomios);
    matrices_descomposicion instancia_matrices_descomposicion = generador_matrices_descomposicion(f, grado_polinomios);
    //std::cout << instancia_matrices_descomposicion.k[0][0][3];
    //Se generan los valores iniciales.
    //CHAPUZ:
    //instancia_matrices_descomposicion.g[0][0] = instancia_matrices_descomposicion.g[1][0] + 1e-5;
    //EXITO SE HA IDENTIFICADO LA FUENTE DEL ERROR!!!
    double* valores = new double[4 + 4*(grado_polinomios + 1)];
    //AAAQQQUUUUIIIIÍ VA LA INICIALIZACIÓN DE "VALORES".
    for (int i = 0; i < grado_polinomios + 1; i++){
        valores[i] = 0.0;
        valores[i + grado_polinomios + 1] = 0.0;
        valores[i + 2*(grado_polinomios + 1)] = 0.0;
        valores[i + 3*(grado_polinomios + 1)] = 0.0;
    }
    //Se asignan valores necesarios en [A, dA/dt, B, dB/dt, mu, alpha].
    valores[2*(grado_polinomios + 1)] = 1.0;
    valores[4*(grado_polinomios + 1)] = mu_inicial;
    valores[1 + 4*(grado_polinomios + 1)] = alpha_inicial;
    valores[2 + 4*(grado_polinomios + 1)] = dmudt_inicial;
    valores[3 + 4*(grado_polinomios + 1)] = dalphadt_inicial;
    //Se ejecuta el método RK4.
    for (int i = 0; i < numero_subdivisiones_tiempo; i++){
        //Se calculan los valores k.
        double* k_1 = funcion_EDO(valores, instancia_matrices_descomposicion, grado_polinomios, k_const, T_0, lambda);
        double* temp = new double[4 + 4*(grado_polinomios + 1)];
        for (int j = 0; j < 4 + 4*(grado_polinomios + 1); j++){
            temp[j] = valores[j] + 0.5*paso_temporal*k_1[j];
        }
        double* k_2 = funcion_EDO(temp, instancia_matrices_descomposicion, grado_polinomios, k_const, T_0, lambda);
        for (int j = 0; j < 4 + 4*(grado_polinomios + 1); j++){
            temp[j] = valores[j] + 0.5*paso_temporal*k_2[j];
        }
        double* k_3 = funcion_EDO(temp, instancia_matrices_descomposicion, grado_polinomios, k_const, T_0, lambda);
        for (int j = 0; j < 4 + 4*(grado_polinomios + 1); j++){
            temp[j] = valores[j] + paso_temporal*k_3[j];
        }
        double* k_4 = funcion_EDO(temp, instancia_matrices_descomposicion, grado_polinomios, k_const, T_0, lambda);
        //Se actualizan los valores.
        for (int j = 0; j < 4 + 4*(grado_polinomios + 1); j++){
            valores[j] = valores[j] + paso_temporal*(k_1[j] + 2.0*k_2[j] + 2.0*k_3[j] + k_4[j])/6.0;
        }
        //Se eliminan los arreglos generados.
        delete[] temp;
        delete[] k_1;
        delete[] k_2;
        delete[] k_3;
        delete[] k_4;
//        //Otro chapuz...
//        valores[2*(grado_polinomios + 1)] = valores[2*(grado_polinomios + 1)]*1.00001;
//        //Se imprimen los resultados para A.
//        std::cout << "A:" << std::endl;
//        for (int j = 0; j < grado_polinomios + 1; j++){
//            std::cout << valores[j] << ", ";
//        }
//        std::cout << std::endl;
//        //Se imprimen los resultados para B.
//        std::cout << "B: " << i <<std::endl;
//        for (int j = 0; j < grado_polinomios + 1; j++){
//            std::cout << valores[j + 2*(grado_polinomios + 1)] << ", ";
//        }
//        std::cout << std::endl;
//        if (std::abs(valores[2*(grado_polinomios + 1)]) > 10.0){
//            i = numero_subdivisiones_tiempo;
//        }
    }
    //Se finaliza el proceso para medir el tiempo de ejecucion.
    }
    auto t2 = high_resolution_clock::now();
    duration<double,std::milli> ms_double = t2-t1;
    std::cout << ms_double.count() << "ms\n";
//    //Se imprimen los resultados para A.
//    std::cout << "A:" << std::endl;
//    for (int i = 0; i < grado_polinomios + 1; i++){
//        std::cout << valores[i] << ", ";
//    }
//    std::cout << std::endl;
//    //Se imprimen los resultados para B.
//    std::cout << "B:" << std::endl;
//    for (int i = 0; i < grado_polinomios + 1; i++){
//        std::cout << valores[i + 2*(grado_polinomios + 1)] << ", ";
//    }
//    std::cout << std::endl;
//    //Imprimiremos el resultado de y en los puntos s=39 a 45.
//    std::cout << "Resultado:" << std::endl;
//    double mu_final = valores[4*(grado_polinomios + 1)];
//    double alpha_final = valores[1 + 4*(grado_polinomios + 1)];
//    for (int i = 39; i < 46; i++){
//        double resultado = 0.0;
//        for (int j = 0; j < grado_polinomios + 1; j++){
//            resultado = resultado + valores[j + 2*(grado_polinomios + 1)]*evaluacion_polinomio(f[j], ((double)(i)-mu_final)*alpha_final, grado_polinomios);
//        }
//        resultado = resultado*std::exp(-0.5*(((double)(i)-mu_final)*alpha_final)*(((double)(i)-mu_final)*alpha_final));
//        std::cout << resultado << std::endl;
//    }
//    std::cout << std::endl << "alpha: " << alpha_final;
    return 0;
}
