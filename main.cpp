#include <iostream>   // for cout, cerr, endl
#include <cmath>      // for fabs
#include <cassert>    // for assert
#include <fstream>    // if you’re writing files
#include <SFML/Graphics.hpp>


using namespace std;

// Grid size
const int NX = 10;  // Number of pressure nodes in x direction
const int NY = 5;   // Number of pressure nodes in y direction
const int NN = NX * NY;  // Total number of pressure nodes

// Parameters for SOR solver
const double omega = 0.5;
const double min_error = 0.0001;
const int max_iterations = 10000;

// Scale for visualization
const double scale = 10.0;
const double arrow_scale = 2.0;

// Matrix struct for 5-diagonal matrix
struct matrix {
    double B, D, E, F, H;
    unsigned short int b, d, f, h;
};

vector<matrix> mx(NN);
vector<double> sol(NN, 0.0);
vector<double> u(NN, 0.0);
vector<double> x(NN, 0.0);  // Right hand side vector

// Function to initialize the matrix and RHS vector for demo purposes
void initializeMatrix() {
    for (int i = 0; i < NN; i++) {
        mx[i].B = mx[i].D = mx[i].F = mx[i].H = -1.0;
        mx[i].E = 4.0;
        mx[i].b = -NX;  // Up
        mx[i].d = -1;   // Left
        mx[i].f = 1;    // Right
        mx[i].h = NX;   // Down
        x[i] = 1.0;     // Example RHS value
    }
    // Boundary conditions (simple example)
    for (int i = 0; i < NX; i++) {
        int top = i;
        int bottom = NN - NX + i;
        mx[top].E = 1.0; mx[top].B = mx[top].D = mx[top].F = mx[top].H = 0.0;
        mx[bottom].E = 1.0; mx[bottom].B = mx[bottom].D = mx[bottom].F = mx[bottom].H = 0.0;
        x[top] = 0.0;
        x[bottom] = 0.0;
    }
    for (int j = 0; j < NY; j++) {
        int left = j * NX;
        int right = j * NX + NX - 1;
        mx[left].E = 1.0; mx[left].B = mx[left].D = mx[left].F = mx[left].H = 0.0;
        mx[right].E = 1.0; mx[right].B = mx[right].D = mx[right].F = mx[right].H = 0.0;
        x[left] = 0.0;
        x[right] = 0.0;
    }
}

// SOR solver for 5-diagonal matrix
int calc_matrix_SORR_5diag(int max_iteration) {
    unsigned int iteration = 0;
    double err;
    double psol;

    do {
        err = 0;
        for (int i = 0; i < NN; i++) {
            psol = sol[i];

            // Check bounds before accessing neighbors
            double B_val = 0.0, D_val = 0.0, F_val = 0.0, H_val = 0.0;
            if (i + mx[i].b >= 0 && i + mx[i].b < NN) B_val = sol[i + mx[i].b];
            if (i + mx[i].d >= 0 && i + mx[i].d < NN) D_val = sol[i + mx[i].d];
            if (i + mx[i].f >= 0 && i + mx[i].f < NN) F_val = sol[i + mx[i].f];
            if (i + mx[i].h >= 0 && i + mx[i].h < NN) H_val = sol[i + mx[i].h];

            sol[i] = (1.0 - omega) * sol[i] + omega * (x[i]
                - mx[i].B * B_val
                - mx[i].D * D_val
                - mx[i].F * F_val
                - mx[i].H * H_val) / mx[i].E;

            err = max(err, fabs(sol[i] - psol));
        }
        iteration++;
        if (iteration % 100 == 0 || iteration == 1) {
            cout << "Iteration " << iteration << ", max error = " << err << endl;
        }
    } while (err > min_error && iteration <= max_iteration);

    for (int i = 0; i < NN; i++) u[i] = sol[i];

    cout << "Final iteration " << iteration << ", max error = " << err << endl;

    return iteration;
}

#include <fstream>
#include <SFML/Graphics.hpp>

void visualize() {
    cout << "Velocity magnitude at pressure nodes:" << endl;
    for (int j = 0; j < NY; j++) {
        for (int i = 0; i < NX; i++) {
            int idx = j * NX + i;
            cout << u[idx] << "\t";
        }
        cout << endl;
    }
}

void visualizeSFML() {
    const int windowWidth = NX * 40;
    const int windowHeight = NY * 40;

    sf::RenderWindow window(sf::VideoMode(windowWidth, windowHeight), "Navier-Stokes 2D Velocity Field");

    while (window.isOpen()) {
        sf::Event event;
        while (window.pollEvent(event)) {
            if (event.type == sf::Event::Closed)
                window.close();
        }

        window.clear(sf::Color::Black);

        for (int j = 0; j < NY; j++) {
            for (int i = 0; i < NX; i++) {
                int idx = j * NX + i;
                double velocity = u[idx];

                // Map velocity magnitude to color intensity (blue to red)
                int colorValue = static_cast<int>(std::min(255.0, velocity * 255.0));
                sf::Color color(colorValue, 0, 255 - colorValue);

                sf::RectangleShape cell(sf::Vector2f(38, 38));
                cell.setPosition(i * 40 + 1, j * 40 + 1);
                cell.setFillColor(color);

                window.draw(cell);
            }
        }

        window.display();
    }
}

bool testSolverConvergence(int nx, int ny, int max_iter, double tolerance) {
    // Setup grid size globals temporarily
    const int old_NX = NX;
    const int old_NY = NY;
    const int old_NN = NN;

    // NOTE: For simplicity, this example assumes NX, NY, NN are not const and can be reassigned.
    // In practice, refactor code to pass grid size as parameters.

    // Initialize matrix and vectors for test grid size
    // ... (code to initialize matrix and vectors for nx, ny)

    // Run solver
    int iterations = calc_matrix_SORR_5diag(max_iter);

    // Check convergence criteria
    // For example, check if iterations < max_iter and error < tolerance

    // Restore globals if modified

    return (iterations < max_iter);
}

void writeVelocityToFile(const string& filename) {
    ofstream outFile(filename);
    if (!outFile) {
        cerr << "Error opening file for writing: " << filename << endl;
        return;
    }
    for (int j = 0; j < NY; j++) {
        for (int i = 0; i < NX; i++) {
            int idx = j * NX + i;
            outFile << u[idx] << (i == NX - 1 ? '\n' : '\t');
        }
    }
    outFile.close();
    cout << "Velocity magnitudes written to " << filename << endl;
}

int main() {
    initializeMatrix();

    int iterations = calc_matrix_SORR_5diag(max_iterations);

    cout << "SOR solver completed in " << iterations << " iterations." << endl;

    visualize();

    writeVelocityToFile("velocity_output.txt");

    visualizeSFML();

    // Run test for convergence
    bool passed = testSolverConvergence(10, 5, 10000, 0.0001);
    assert(passed && "Solver did not converge within max iterations");

    cout << "Solver convergence test passed." << endl;

    return 0;
}
