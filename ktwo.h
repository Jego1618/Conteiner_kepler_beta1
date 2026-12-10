#pragma once // Evita que esta cabecera se incluya más de una vez en la misma
             // traducción.

#include "particle.h" // Reutiliza la definición ya existente de struct Object.
#include <array> // Proporciona std::array para agrupar los 3 integradores sin duplicar código.
#include <cmath>   // Proporciona std::abs para el valor absoluto del área.
#include <cstddef> // Proporciona std::size_t para contar pasos e índices.
#include <fstream> // Proporciona std::ofstream para escribir el archivo de salida.
#include <print>  // Proporciona std::println para formatear texto en C++23.
#include <random> // Proporciona std::mt19937 y distribuciones uniformes.
#include <string> // Proporciona std::string para nombres de integradores.
#include <valarray> // Proporciona std::valarray para las coordenadas R, V y F de Object.
#include <vector> // Proporciona std::vector<Object> para recibir los cuerpos desde main.

struct TimeInterval { // Representa un intervalo de tiempo cerrado [start, end].
  double start = 0.0; // Tiempo inicial del intervalo.
  double end = 0.0;   // Tiempo final del intervalo.

  bool
  contains(double t) const noexcept { // Indica si t cae dentro de [start, end].
    return t >= start && t <= end;    // Comparación inclusiva de los extremos.
  } // Fin de contains.
}; // Fin de TimeInterval.

struct AreaTracker { // Acumula el área barrida, el tiempo transcurrido y los
                     // pasos en un intervalo.
  TimeInterval interval{}; // Ventana temporal asociada a este acumulador.
  double area = 0.0;       // Área total acumulada en este intervalo.
  double elapsed = 0.0; // Tiempo real acumulado (suma de dt) en este intervalo.
  std::size_t steps =
      0; // Número de pasos de integración registrados en este intervalo.

  void add_step(double dt, double x_prev, double y_prev, double x_curr,
                double y_curr) noexcept { // Suma un paso.
    // Área del triángulo entre el origen (0,0), (x_prev, y_prev) y (x_curr,
    // y_curr).
    area += 0.5 * std::abs(x_prev * y_curr -
                           y_prev * x_curr); // Acumula el incremento de área.
    elapsed += dt; // Suma dt al tiempo acumulado en el intervalo.
    ++steps;       // Incrementa el contador de pasos.
  } // Fin de add_step.
}; // Fin de AreaTracker.

struct IntegratorAreas { // Guarda las dos mediciones de área correspondientes a
                         // un integrador.
  std::string
      name{}; // Nombre del integrador ("Leapfrog", "RK4", "Euler explicito").
  std::size_t index =
      0; // Índice del planeta dentro de std::vector<Object> (1, 2 o 3).
  AreaTracker first{};  // Medición en el primer intervalo aleatorio.
  AreaTracker second{}; // Medición en el segundo intervalo aleatorio.

  double abs_diff() const noexcept { // Diferencia absoluta entre las áreas del
                                     // primer y segundo intervalo.
    return std::abs(first.area - second.area); // Devuelve |A1 - A2|.
  } // Fin de abs_diff.

  double rel_diff() const
      noexcept { // Diferencia relativa respecto al promedio de ambas áreas.
    const double denom =
        0.5 * (first.area + second.area); // Promedio (A1 + A2) / 2.
    return (denom > 0.0) ? (abs_diff() / denom)
                         : 0.0; // Evita división por cero si ambas áreas son 0.
  } // Fin de rel_diff.
}; // Fin de IntegratorAreas.

struct KeplerSecondLaw { // Coordina una misma duración D y dos intervalos para
                         // los 3 integradores.
  int seed = 0;          // Semilla entera para reproducir D y los intervalos.
  double t_final = 0.0;  // Tiempo final TF de la simulación.
  double duration = 0.0; // Duración aleatoria D común a los dos intervalos y a
                         // los tres métodos.
  TimeInterval interval1{}; // Primer intervalo aleatorio [s1, s1 + D].
  TimeInterval interval2{}; // Segundo intervalo aleatorio [s2, s2 + D].

  // Arreglo de 3 rastreadores: [0] -> índice 1 (Leapfrog), [1] -> índice 2
  // (RK4), [2] -> índice 3 (Euler explícito).
  std::array<IntegratorAreas, 3> trackers{
      {IntegratorAreas{"Leapfrog", 1, {}, {}},
       IntegratorAreas{"RK4", 2, {}, {}},
       IntegratorAreas{"Euler explicito", 3, {}, {}}}};

  void init(int s, double tf,
            double min_duration =
                0.0) { // Sortea D y los dos intervalos con la misma semilla.
    seed = s;          // Guarda la semilla.
    t_final = tf;      // Guarda el tiempo final.

    for (auto &tr :
         trackers) { // Reinicia los acumuladores de los tres integradores.
      tr.first = AreaTracker{};  // Limpia la primera medición.
      tr.second = AreaTracker{}; // Limpia la segunda medición.
    } // Fin del bucle de reinicio.

    std::mt19937 rng(
        seed); // Generador Mersenne Twister de 32 bits sembrado con 'seed'.

    const double lower_d = (min_duration > 0.0 && min_duration < t_final)
                               ? min_duration
                               : 0.0; // Límite inferior de D.
    std::uniform_real_distribution<double> dist_d(
        lower_d, t_final);  // Distribución uniforme para D en [lower_d, TF].
    duration = dist_d(rng); // Sortea la duración D.

    const double max_start =
        t_final -
        duration; // Inicio máximo para que [start, start + D] no supere TF.
    std::uniform_real_distribution<double> dist_start(
        0.0, max_start); // Distribución uniforme para los inicios.

    const double s1 = dist_start(rng); // Sortea el inicio del primer intervalo.
    const double s2 =
        dist_start(rng); // Sortea el inicio del segundo intervalo.

    interval1 = TimeInterval{s1, s1 + duration}; // Define el primer intervalo.
    interval2 = TimeInterval{s2, s2 + duration}; // Define el segundo intervalo.

    for (auto &tr :
         trackers) { // Asigna los mismos intervalos a los tres integradores.
      tr.first.interval = interval1;  // Copia el intervalo 1.
      tr.second.interval = interval2; // Copia el intervalo 2.
    } // Fin de asignación de intervalos.
  } // Fin de init.

  // Actualiza los 3 planetas usando std::vector<Object> previo y actual (el Sol
  // permanece fijo en (0, 0)).
  void update(double t, double dt, const std::vector<Object> &prev_bodies,
              const std::vector<Object> &curr_bodies) {
    const bool in1 = interval1.contains(
        t); // Comprueba una sola vez si t está en el intervalo 1.
    const bool in2 = interval2.contains(
        t);             // Comprueba una sola vez si t está en el intervalo 2.
    if (!in1 && !in2) { // Si t no cae en ninguno de los dos intervalos, no hace
                        // nada en este paso.
      return;           // Sale temprano del método update.
    } // Fin de comprobación rápida.

    for (auto &tr : trackers) { // Actualiza las mediciones para Leapfrog (1),
                                // RK4 (2) y Euler explícito (3).
      const std::size_t idx =
          tr.index; // Índice del planeta correspondiente a este integrador.

      // Como el Sol está fijo en (0, 0), el vector posición coincide
      // directamente con R[idx].
      const double x_prev =
          prev_bodies[idx].R[0]; // Coordenada X previa del planeta.
      const double y_prev =
          prev_bodies[idx].R[1]; // Coordenada Y previa del planeta.
      const double x_curr =
          curr_bodies[idx].R[0]; // Coordenada X actual del planeta.
      const double y_curr =
          curr_bodies[idx].R[1]; // Coordenada Y actual del planeta.

      if (in1) { // Si t pertenece al primer intervalo:
        tr.first.add_step(dt, x_prev, y_prev, x_curr,
                          y_curr); // Acumula área en first.
      } // Fin de actualización en intervalo 1.
      if (in2) { // Si t pertenece al segundo intervalo:
        tr.second.add_step(dt, x_prev, y_prev, x_curr,
                           y_curr); // Acumula área en second.
      } // Fin de actualización en intervalo 2.
    } // Fin del bucle sobre los 3 integradores.
  } // Fin de update.

  bool print_areas() const { // Escribe el reporte de las áreas en "areas.md" usando unidades del SI.
        std::ofstream file("areas.md"); // Abre el archivo "areas.md" para escritura.
        if (!file.is_open()) { // Verifica si el archivo se abrió correctamente.
            return false; // Retorna false si hubo error de apertura.
        } // Fin de comprobación de archivo.

        // Toma los pasos del primer rastreador (los 3 integradores avanzan con el mismo dt y los mismos intervalos).
        const std::size_t steps_1 = trackers[0].first.steps; // Pasos acumulados en el intervalo 1.
        const std::size_t steps_2 = trackers[0].second.steps; // Pasos acumulados en el intervalo 2.

        std::println(file, "# Verificación de la Segunda Ley de Kepler (SI)\n"); // Título principal del reporte.

        std::println(file, "## Parámetros e intervalos comunes (SI)\n"); // Parámetros compartidos por los 3 integradores.
        std::println(file, "- **Sol:** fijo en `(0, 0)` m"); // Posición del Sol en metros.
        std::println(file, "- **Semilla (`seed`):** {}", seed); // Semilla entera utilizada.
        std::println(file, "- **Tiempo final (`TF`):** {:.15g} s", t_final); // Tiempo final en segundos.
        std::println(file, "- **Duración (`D`):** {:.15g} s", duration); // Duración aleatoria D en segundos.
        std::println(file, "- **Intervalo 1:** [{:.15g}, {:.15g}] s (pasos: {})", interval1.start, interval1.end, steps_1); // Rango y pasos del intervalo 1.
        std::println(file, "- **Intervalo 2:** [{:.15g}, {:.15g}] s (pasos: {})\n", interval2.start, interval2.end, steps_2); // Rango y pasos del intervalo 2.

        std::println(file, "## Áreas por integrador (SI)\n"); // Tabla sin índice ni pasos, con unidades en m^2 y porcentaje.
        std::println(
            file,
            "| Integrador | Área 1 (m^2) | Área 2 (m^2) | \\|A1 - A2\\| (m^2) | Error relativo (%) |"
        ); // Encabezado de tabla escapando los pipes de |A1 - A2|.
        std::println(
            file,
            "| :--- | :---: | :---: | :---: | :---: |"
        ); // Alineación de columnas en Markdown.

        for (const auto& tr : trackers) { // Recorre Leapfrog, RK4 y Euler explícito.
            const double rel_pct = 100.0 * tr.rel_diff(); // Convierte la diferencia relativa a porcentaje.
            std::println(
                file,
                "| {} | {:.15g} | {:.15g} | {:.15g} | {:.15g} |",
                tr.name,        // Nombre del integrador.
                tr.first.area,  // Área del intervalo 1 en m^2.
                tr.second.area, // Área del intervalo 2 en m^2.
                tr.abs_diff(),  // Diferencia absoluta en m^2.
                rel_pct         // Error relativo porcentual en %.
            ); // Fin de fila de la tabla.
        } // Fin del bucle sobre integradores.

        return true; // Indica que el archivo se escribió sin errores.
    } // Fin de print_areas.
}; // Fin de KeplerSecondLaw.