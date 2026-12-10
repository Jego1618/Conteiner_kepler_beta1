#pragma once // Evita que esta cabecera se incluya más de una vez en la misma traducción.

#include "particle.h" // Reutiliza la definición ya existente de struct Object.
#include "kone.h" // Reutiliza la definición ya existente de struct Object.
#include <array>      // Proporciona std::array para agrupar los 3 integradores sin duplicar código.
#include <cmath>      // Proporciona std::abs, std::atan2, std::sqrt y constantes matemáticas.
#include <cstddef>    // Proporciona std::size_t para índices de cuerpos.
#include <fstream>    // Proporciona std::ofstream para escribir el archivo de salida.
#include <numbers>    // Proporciona std::numbers::pi en C++20/C++23.
#include <print>      // Proporciona std::println para formatear texto en C++23.
#include <string>     // Proporciona std::string para nombres de integradores.
#include <valarray>   // Proporciona std::valarray para las coordenadas R, V y F de Object.
#include <vector>     // Proporciona std::vector<Object> para recibir los cuerpos desde main.

struct PeriodTracker { // Almacena la evolución angular y los tiempos de cruce en 2*pi y 4*pi.
    std::string name{};       // Nombre del integrador ("Leapfrog", "RK4", "Euler explicito").
    std::size_t index = 0;    // Índice del planeta dentro de std::vector<Object> (1, 2 o 3).
    double theta_prev = 0.0;  // Ángulo polar acumulado en el paso anterior (en radianes).
    double theta_curr = 0.0;  // Ángulo polar acumulado en el paso actual (en radianes).

    bool crossed_2pi = false; // Indica si ya se detectó el cruce por 2*pi (primera vuelta).
    bool crossed_4pi = false; // Indica si ya se detectó el cruce por 4*pi (segunda vuelta).

    double t_2pi = 0.0;       // Instante interpolado en el que theta alcanza 2*pi (en s).
    double t_4pi = 0.0;       // Instante interpolado en el que theta alcanza 4*pi (en s).

    void reset() noexcept { // Reinicia el estado del rastreador antes de una simulación.
        theta_prev = 0.0;     // Parte desde ángulo 0.0 rad.
        theta_curr = 0.0;     // Reinicia el ángulo actual a 0.0 rad.
        crossed_2pi = false;  // Marca 2*pi como aún no alcanzado.
        crossed_4pi = false;  // Marca 4*pi como aún no alcanzado.
        t_2pi = 0.0;          // Limpia el tiempo de cruce en 2*pi.
        t_4pi = 0.0;          // Limpia el tiempo de cruce en 4*pi.
    } // Fin de reset.

    // Interpola el instante exacto en que el ángulo acumulado cruza un umbral 'target' entre t_prev y t_curr.
    static double interpolate_crossing(double t_prev, double t_curr, double th_prev, double th_curr, double target) noexcept {
        const double dth = th_curr - th_prev; // Variación angular en el paso.
        if (dth <= 0.0) { // Protección ante un paso angular nulo o no positivo.
            return t_curr; // Devuelve el tiempo actual como respaldo seguro.
        } // Fin de protección.
        const double frac = (target - th_prev) / dth; // Fracción del paso donde se alcanza 'target'.
        return t_prev + frac * (t_curr - t_prev); // Tiempo interpolado en segundos.
    } // Fin de interpolate_crossing.

    // Acumula el desplazamiento angular en un paso y detecta los cruces en 2*pi y 4*pi.
    void step(double t_prev, double t_curr, double x_prev, double y_prev, double x_curr, double y_curr) noexcept {
        constexpr double two_pi = 2.0 * std::numbers::pi; // Umbral angular de una vuelta completa (2*pi rad).
        constexpr double four_pi = 4.0 * std::numbers::pi; // Umbral angular de dos vueltas completas (4*pi rad).

        // Producto cruz en 2D (x1*y2 - y1*x2) y producto punto (x1*x2 + y1*y2) para dtheta continuo.
        const double cross = x_prev * y_curr - y_prev * x_curr; // Componente Z del producto cruz r_prev x r_curr.
        const double dot   = x_prev * x_curr + y_prev * y_curr; // Producto escalar r_prev . r_curr.
        const double dtheta = std::atan2(cross, dot); // Cambio de ángulo firmado en radianes.

        theta_prev = theta_curr; // Guarda el ángulo acumulado previo.
        theta_curr = theta_prev + dtheta; // Actualiza el ángulo acumulado actual.

        if (!crossed_2pi && theta_prev < two_pi && theta_curr >= two_pi) { // Detecta el cruce por 2*pi.
            t_2pi = interpolate_crossing(t_prev, t_curr, theta_prev, theta_curr, two_pi); // Interpola t en 2*pi.
            crossed_2pi = true; // Marca que la primera vuelta se completó.
        } // Fin de detección en 2*pi.

        if (!crossed_4pi && theta_prev < four_pi && theta_curr >= four_pi) { // Detecta el cruce por 4*pi.
            t_4pi = interpolate_crossing(t_prev, t_curr, theta_prev, theta_curr, four_pi); // Interpola t en 4*pi.
            crossed_4pi = true; // Marca que la segunda vuelta se completó.
        } // Fin de detección en 4*pi.
    } // Fin de step.

    bool has_period_1() const noexcept { // Indica si se dispone del primer periodo T1.
        return crossed_2pi; // Como theta(0) = 0, T1 corresponde al cruce en 2*pi.
    } // Fin de has_period_1.

    bool has_period_2() const noexcept { // Indica si se dispone del segundo periodo T2.
        return crossed_2pi && crossed_4pi; // Requiere ambos cruces: 2*pi y 4*pi.
    } // Fin de has_period_2.

    double period_1() const noexcept { // Primer periodo orbital T1 (en s).
        return t_2pi; // Tiempo transcurrido desde t = 0 hasta theta = 2*pi.
    } // Fin de period_1.

    double period_2() const noexcept { // Segundo periodo orbital T2 (en s).
        return t_4pi - t_2pi; // Tiempo transcurrido entre theta = 2*pi y theta = 4*pi.
    } // Fin de period_2.

    double mean_period() const noexcept { // Promedio de periodos medidos (en s).
        if (crossed_4pi) { // Si completó dos vueltas:
            return 0.5 * t_4pi; // Promedio exacto de T1 y T2: (t_2pi + (t_4pi - t_2pi)) / 2 = t_4pi / 2.
        } // Fin caso dos vueltas.
        if (crossed_2pi) { // Si solo completó una vuelta:
            return t_2pi; // Devuelve T1.
        } // Fin caso una vuelta.
        return 0.0; // Sin vueltas completas aún.
    } // Fin de mean_period.
}; // Fin de PeriodTracker.

struct KeplerThirdLaw { // Gestiona el semieje mayor teórico, el periodo teórico y los 3 integradores.
    double G = 0.0;          // Constante de gravitación universal (en unidades SI).
    double M_sun = 0.0;      // Masa del Sol fijo en (0, 0) (en kg).
    double m_planet = 0.0;   // Masa del planeta (en kg).
    double r0 = 0.0;         // Distancia radial inicial (en m).
    double v0 = 0.0;         // Rapidez inicial (en m/s).
    double a_semi = 0.0;     // Semieje mayor teórico 'a' (en m).
    double T_theory = 0.0;   // Periodo teórico según la Tercera Ley de Kepler (en s).
    double K_theory = 0.0;   // Constante teórica T^2 / a^3 = 4 * pi^2 / (G * (M + m)) (en s^2 / m^3).

    // Arreglo de 3 rastreadores: [0] -> índice 1 (Leapfrog), [1] -> índice 2 (RK4), [2] -> índice 3 (Euler explícito).
    std::array<PeriodTracker, 3> trackers{{
        PeriodTracker{"Leapfrog", 1},
        PeriodTracker{"RK4", 2},
        PeriodTracker{"Euler explicito", 3}
    }};

    // Calcula el semieje mayor teórico a partir de G, M, m, v0 y r0.
    

    void init(double g_const, double mass_sun, double mass_planet, double vel0, double rad0) { // Inicializa parámetros teóricos.
        G = g_const; // Guarda G.
        M_sun = mass_sun; // Guarda la masa del Sol.
        m_planet = mass_planet; // Guarda la masa del planeta.
        r0 = rad0; // Guarda r0.
        v0 = vel0; // Guarda v0.

        a_semi = major_semi_axis(G, M_sun, m_planet, v0, r0); // Calcula el semieje mayor teórico 'a' (en m).
        const double mu = G * (M_sun + m_planet); // Calcula mu = G * (M + m).

        // Tercera Ley de Kepler: T = 2 * pi * sqrt(a^3 / mu).
        T_theory = 2.0 * std::numbers::pi * std::sqrt((a_semi * a_semi * a_semi) / mu); // Periodo teórico en s.

        // Relación constante T^2 / a^3 = 4 * pi^2 / mu.
        K_theory = (4.0 * std::numbers::pi * std::numbers::pi) / mu; // Constante teórica en s^2 / m^3.

        for (auto& tr : trackers) { // Reinicia los 3 rastreadores angulares.
            tr.reset(); // Limpia ángulos acumulados y marcas de 2*pi / 4*pi.
        } // Fin de reinicio.
    } // Fin de init.

    // Actualiza el ángulo polar y detecta 2*pi y 4*pi para los 3 planetas usando prev_bodies y curr_bodies.
    void update(double t_prev, double t_curr, const std::vector<Object>& prev_bodies, const std::vector<Object>& curr_bodies) noexcept {
        for (auto& tr : trackers) { // Recorre Leapfrog (1), RK4 (2) y Euler explícito (3).
            const std::size_t idx = tr.index; // Índice del planeta en el vector.

            // Como el Sol está fijo en (0, 0), las coordenadas del planeta ya son relativas al origen.
            const double x_prev = prev_bodies[idx].R[0]; // Coordenada X previa del planeta.
            const double y_prev = prev_bodies[idx].R[1]; // Coordenada Y previa del planeta.
            const double x_curr = curr_bodies[idx].R[0]; // Coordenada X actual del planeta.
            const double y_curr = curr_bodies[idx].R[1]; // Coordenada Y actual del planeta.

            tr.step(t_prev, t_curr, x_prev, y_prev, x_curr, y_curr); // Avanza ángulo y revisa cruces en 2*pi y 4*pi.
        } // Fin del bucle sobre integradores.
    } // Fin de update.

    bool print_periods() const { // Escribe el reporte de periodos y Tercera Ley de Kepler en "periodos.md".
        std::ofstream file("periodos.md"); // Abre "periodos.md" para escritura.
        if (!file.is_open()) { // Verifica si el archivo se abrió correctamente.
            return false; // Retorna false si hubo error al abrir.
        } // Fin de verificación.

        std::println(file, "# Verificación de la Tercera Ley de Kepler (SI)\n"); // Título principal.

        std::println(file, "## Parámetros teóricos (SI)\n"); // Sección con parámetros y valores teóricos.
        std::println(file, "- **Sol:** fijo en `(0, 0)` m"); // Sol fijo en el origen.
        std::println(file, "- **Semieje mayor teórico (`a`):** {:.15g} m", a_semi); // Semieje mayor en metros.
        std::println(file, "- **Periodo teórico (`T_teórico`):** {:.15g} s", T_theory); // Periodo teórico en segundos.
        std::println(file, "- **Constante teórica (`T^2 / a^3`):** {:.15g} s^2/m^3\n", K_theory); // Constante de Kepler en SI.

        std::println(file, "## Medición de periodos por integrador (SI)\n"); // Tabla comparativa de periodos.
        std::println(
            file,
            "| Integrador | T1 (2\\pi) (s) | T2 (4\\pi) (s) | Error rel. T1 (%) | Error rel. T2 (%) | T^2 / a^3 (s^2/m^3) |"
        ); // Encabezado de tabla en Markdown.
        std::println(
            file,
            "| :--- | :---: | :---: | :---: | :---: | :---: |"
        ); // Alineación de columnas.

        for (const auto& tr : trackers) { // Recorre Leapfrog, RK4 y Euler explícito.
            // Si no alcanzó 2*pi, muestra "N/A"; si sí lo alcanzó, imprime T1 en segundos.
            const std::string t1_str = tr.has_period_1()
                ? std::format("{:.15g}", tr.period_1())
                : std::string("N/A");

            // Si no alcanzó 4*pi, muestra "N/A"; si sí lo alcanzó, imprime T2 en segundos.
            const std::string t2_str = tr.has_period_2()
                ? std::format("{:.15g}", tr.period_2())
                : std::string("N/A");

            // Error relativo porcentual de T1 respecto a T_theory.
            const std::string err1_str = (tr.has_period_1())
                ? std::format("{:.15g}", 100.0 * std::abs(tr.period_1() - T_theory) / T_theory)
                : std::string("N/A");

            // Error relativo porcentual de T2 respecto a T_theory.
            const std::string err2_str = (tr.has_period_2())
                ? std::format("{:.15g}", 100.0 * std::abs(tr.period_2() - T_theory) / T_theory)
                : std::string("N/A");

            // Evalúa T^2 / a^3 usando T2 si completó dos vueltas, o T1 si completó una.
            const double t_ref = tr.has_period_2() ? tr.period_2() : (tr.has_period_1() ? tr.period_1() : 0.0);
            const std::string ratio_str = (t_ref > 0.0 && a_semi > 0.0)
                ? std::format("{:.15g}", (t_ref * t_ref) / (a_semi * a_semi * a_semi))
                : std::string("N/A");

            std::println(
                file,
                "| {} | {} | {} | {} | {} | {} |",
                tr.name,   // Nombre del integrador.
                t1_str,    // Periodo T1 en s.
                t2_str,    // Periodo T2 en s.
                err1_str,  // Error relativo de T1 en %.
                err2_str,  // Error relativo de T2 en %.
                ratio_str  // Razón numérica T^2 / a^3 en s^2/m^3.
            ); // Fin de fila de tabla.
        } // Fin del bucle sobre integradores.

        return true; // Indica que el archivo se escribió sin errores.
    } // Fin de print_periods.
}; // Fin de KeplerThirdLaw.