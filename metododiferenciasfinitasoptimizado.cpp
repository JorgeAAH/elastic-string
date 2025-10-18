#include <iostream>
#include <cmath>
#include <chrono>

double posicion_inicial_y(double s){
   return 0.751125544*std::exp(-0.5*s*s);
}
double derivada_inicial_y_respecto_t(double s){
   return 0.237526752*s*std::exp(-0.5*s*s);
}
double primera_derivada_diferencias_finitas(double derecha, double izquierda, double inverso_salto){
   return 0.5*inverso_salto*(derecha-izquierda);
}
double segunda_derivada_diferencias_finitas(double derecha, double centro, double izquierda, double inverso_salto){
   return inverso_salto*inverso_salto*(derecha-2*centro+izquierda);
}

int main(){
   //Se declaran las constantes del sistema fisico.
   double densidad_lineal = 10.0;
   double tension_inicial = 1.0;
   double k_resorte = 1.1;
   //Se declaran las constantes de la simulacion.
   double tiempo_total = 100.0;
   double longitud_total = 52.0;
   int numero_subdivisiones_longitud = 10000*52;
   int numero_subdivisiones_tiempo = 10000*66; //La eleccion de esta variable es importante para la estabilidad.
   //Se descubrio que 33 es el minimo valor estable. 
   //Se comenzara trabajando con 52 divisiones para la longitud y 2*33 divisiones para el tiempo.
   double h_longitud = longitud_total/numero_subdivisiones_longitud;
   double k_tiempo = tiempo_total/numero_subdivisiones_tiempo;
   //Se precalculan estos valores para evitar divisiones.
   double k_lambda = k_resorte/densidad_lineal;
   double T_lambda = tension_inicial/densidad_lineal;
   double Tmenosk_lambda = (tension_inicial-k_resorte)/densidad_lineal;
   double inversa_h_longitud = 1/h_longitud;
   //double inversa_k_tiempo = 1/k;
   //Se crean las estructuras de memoria para los datos. //ESTA SECCION ESTA OPTIMIZADA.
   double** x = new double*[numero_subdivisiones_tiempo+1]; //Esta estructura almacenara los valores x.
   double* arreglo1_x = new double[numero_subdivisiones_longitud+1];
   double* arreglo2_x = new double[numero_subdivisiones_longitud+1];
   double* arreglo3_x = new double[numero_subdivisiones_longitud+1];
   for (int i = 0; i < numero_subdivisiones_tiempo + 1; i++){
      if (0 == i % 3){
         x[i] = arreglo1_x;
      }
      if (1 == i % 3){
         x[i] = arreglo2_x;
      }
      if (2 == i % 3){
         x[i] = arreglo3_x;
      }
   }
   double** y = new double*[numero_subdivisiones_tiempo+1]; //Esta estructura almacenara los valores x.
   double* arreglo1_y = new double[numero_subdivisiones_longitud+1];
   double* arreglo2_y = new double[numero_subdivisiones_longitud+1];
   double* arreglo3_y = new double[numero_subdivisiones_longitud+1];
   for (int i = 0; i < numero_subdivisiones_tiempo + 1; i++){
      if (0 == i % 3){
         y[i] = arreglo1_y;
      }
      if (1 == i % 3){
         y[i] = arreglo2_y;
      }
      if (2 == i % 3){
         y[i] = arreglo3_y;
      }
   }
   //Se comienza el proceso para medir el tiempo de ejecucion.
   using std::chrono::high_resolution_clock;
   using std::chrono::duration_cast;
   using std::chrono::duration;
   using std::chrono::milliseconds;
   auto t1 = high_resolution_clock::now();
   //Se inicializan las estructuras de datos.
   for (int i = 0; i < numero_subdivisiones_longitud+1; i++){
      x[0][i] = 0.0;
      y[0][i] = posicion_inicial_y(i*h_longitud-10.0);
   }
   x[0][0] = 0.0;
   x[0][numero_subdivisiones_longitud] = 0.0;
   y[0][0] = 0.0;
   y[0][numero_subdivisiones_longitud] = 0.0;
   //Se realiza el primer salto, usando una serie de Maclaurin.
   x[1][0] = 0.0;
   x[1][numero_subdivisiones_longitud] = 0.0;
   y[1][0] = 0.0;
   y[1][numero_subdivisiones_longitud] = 0.0;
   for (int i = 1; i < numero_subdivisiones_longitud; i++){
      //Se calculan las derivadas espaciales para los valores iniciales.
      double temp_dxds = primera_derivada_diferencias_finitas(x[0][i+1],x[0][i-1],inversa_h_longitud);
      double temp_dyds = primera_derivada_diferencias_finitas(y[0][i+1],y[0][i-1],inversa_h_longitud);
      double temp_d2xds2 = segunda_derivada_diferencias_finitas(x[0][i+1],x[0][i],x[0][i-1],inversa_h_longitud);
      double temp_d2yds2 = segunda_derivada_diferencias_finitas(y[0][i+1],y[0][i],y[0][i-1],inversa_h_longitud);
      //Se calculan las derivadas temporales segun las condiciones de frontera y la ecuacion para los valores iniciales.
      double temp_dxdt = 0.0;
      double temp_dydt = derivada_inicial_y_respecto_t(i*h_longitud-10.0);
      double temp_d2xdt2 = k_lambda*temp_d2xds2-Tmenosk_lambda*temp_dyds*temp_d2yds2;
      double temp_d2ydt2 = T_lambda*temp_d2yds2-Tmenosk_lambda*(temp_dxds*temp_d2yds2+temp_dyds*temp_d2xds2);
      //Se utilizan series de Maclaurin para encontrar los datos correspondientes al siguiente tiempo.
      x[1][i] = x[0][i] + k_tiempo*temp_dxdt + 0.5*k_tiempo*k_tiempo*temp_d2xdt2;
      y[1][i] = y[0][i] + k_tiempo*temp_dydt + 0.5*k_tiempo*k_tiempo*temp_d2ydt2;
   }
   //Se realizan todos los saltos siguientes usando diferencias finitas. Ya no hay problema con las condiciones iniciales.
   for (int j = 1; j < numero_subdivisiones_tiempo; j++){
      x[j][0] = 0.0;
      x[j][numero_subdivisiones_longitud] = 0.0;
      y[j][0] = 0.0;
      y[j][numero_subdivisiones_longitud] = 0.0;
      for (int i = 1; i < numero_subdivisiones_longitud; i++){
         //Se calculan las derivadas espaciales para los valores iniciales.
         double temp_dxds = primera_derivada_diferencias_finitas(x[j][i+1],x[j][i-1],inversa_h_longitud);
         double temp_dyds = primera_derivada_diferencias_finitas(y[j][i+1],y[j][i-1],inversa_h_longitud);
         double temp_d2xds2 = segunda_derivada_diferencias_finitas(x[j][i+1],x[j][i],x[j][i-1],inversa_h_longitud);
         double temp_d2yds2 = segunda_derivada_diferencias_finitas(y[j][i+1],y[j][i],y[j][i-1],inversa_h_longitud);
         //Se calculan las derivadas temporales segun las condiciones de frontera y la ecuacion para los valores iniciales.
         double temp_d2xdt2 = k_lambda*temp_d2xds2-Tmenosk_lambda*temp_dyds*temp_d2yds2;
         double temp_d2ydt2 = T_lambda*temp_d2yds2-Tmenosk_lambda*(temp_dxds*temp_d2yds2 + temp_dyds*temp_d2xds2);
         //Se utiliza la ecuacion de diferencias finitas despejada para encontrar el siguiente tiempo.
         x[j+1][i] = k_tiempo*k_tiempo*temp_d2xdt2 + 2.0*x[j][i] - x[j-1][i];
         y[j+1][i] = k_tiempo*k_tiempo*temp_d2ydt2 + 2.0*y[j][i] - y[j-1][i];
      }
   }
   //Se finaliza el proceso para medir el tiempo de ejecucion.
   auto t2 = high_resolution_clock::now();
   duration<double,std::milli> ms_double = t2-t1;
   std::cout << ms_double.count() << "ms\n";
   //Se muestran los resultados.
   for (int i = 10000*32; i < numero_subdivisiones_longitud + 1; i=i+10000){
      std::cout << y[numero_subdivisiones_tiempo][i] << std::endl;
   }
   //Se destruyen las estructuras de memoria para los datos. //ESTA SECCION ESTA OPTIMIZADA.
   delete[] arreglo1_x;
   delete[] arreglo2_x;
   delete[] arreglo3_x;
   delete[] x;
   delete[] arreglo1_y;
   delete[] arreglo2_y;
   delete[] arreglo3_y;
   delete[] y;
   return 0;
}
