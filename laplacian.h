#pragma once

#include <Eigen/Core>
#include <Eigen/Sparse>


// Returns a height field of 1 float per pixel
template <typename Derived>
Eigen::VectorXf normalsToHeightField(const Eigen::MatrixBase<Derived>& normals,
        int width, int height)
{
    const int n_pixels = width * height;

    std::cout << "Compute coeffs\n";
    std::vector<Eigen::Triplet<float>> L_triplets;
    L_triplets.reserve(5 * n_pixels);

    Eigen::VectorXf deltas(n_pixels);

    for (int x=0; x<width; ++x) {
        const int prev_x = x == 0 ? width - 1 : x - 1;
        const int next_x = x == (width - 1) ? 0 : x + 1;
        
        for (int y=0; y<height; ++y) {
            const int curr_pixel = height * x + y;
            L_triplets.emplace_back(curr_pixel, curr_pixel, -4.0f);

            const int prev_y = y == 0 ? height - 1 : y - 1;
            const int next_y = y == (height - 1) ? 0 : y + 1;

            const int prev_pixel_x = height * prev_x + y;
            const int next_pixel_x = height * next_x + y;
            //if (x - 1 >= 0)
            {
                L_triplets.emplace_back(curr_pixel, prev_pixel_x, 1.0f);
            }
            //if (x + 1 < width)
            {
                L_triplets.emplace_back(curr_pixel, next_pixel_x, 1.0f);
            }

            const int prev_pixel_y = height * x + prev_y;
            const int next_pixel_y = height * x + next_y;
            //if (y - 1 >= 0)
            {
                L_triplets.emplace_back(prev_pixel_y, curr_pixel, 1.0f);
            }
            //if (y + 1 < height)
            {
                L_triplets.emplace_back(next_pixel_y, curr_pixel, 1.0f);
            }

            deltas[curr_pixel] = 0.0;
            //if (x + 1 < width && x - 1 >= 0)
            {
                deltas[curr_pixel] += normals[3*next_pixel_x] - normals[3*curr_pixel];
                //deltas[curr_pixel] += normals[3*next_pixel_x] - normals[3*prev_pixel_x];
            }
            //if (y + 1 < height && y - 1 >= 0)
            {
                deltas[curr_pixel] += normals[3*next_pixel_y+1] - normals[3*curr_pixel+1];
                //deltas[curr_pixel] += normals[3*next_pixel_y+1] - normals[3*prev_pixel_y+1];
            }
        }
    }

    Eigen::SparseMatrix<float> L(n_pixels, n_pixels);
    L.setFromTriplets(L_triplets.begin(), L_triplets.end());

    std::cout << "Factor\n";
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<float>> solver(L);
    if (solver.info() != Eigen::Success) {
        std::cerr << "Unable to factor matrix!\n";
        return Eigen::VectorXf::Zero(n_pixels);
    }

    std::cout << "Solve\n";
    return solver.solve(deltas);
}


// Returns a height field of 1 float per pixel
template <typename Derived>
Eigen::VectorXf normalsToHeightField2(const Eigen::MatrixBase<Derived>& normals,
        int width, int height)
{
    const int n_pixels = width * height;

    std::cout << "Compute coeffs\n";
    std::vector<Eigen::Triplet<float>> D_triplets;
    D_triplets.reserve(4 * n_pixels);

    Eigen::VectorXf deltas(2 * n_pixels);

    for (int x=0; x<width; ++x) {
        const int prev_x = x == 0 ? width - 1 : x - 1;
        const int next_x = x == (width - 1) ? 0 : x + 1;
        
        for (int y=0; y<height; ++y) {
            const int curr_pixel = height * x + y;

            const int prev_y = y == 0 ? height - 1 : y - 1;
            const int next_y = y == (height - 1) ? 0 : y + 1;

            const int prev_pixel_x = height * prev_x + y;
            const int next_pixel_x = height * next_x + y;

            D_triplets.emplace_back(2 * curr_pixel, next_pixel_x,  0.5);
            D_triplets.emplace_back(2 * curr_pixel, prev_pixel_x, -0.5);

            const int prev_pixel_y = height * x + prev_y;
            const int next_pixel_y = height * x + next_y;
            
            D_triplets.emplace_back(2 * curr_pixel + 1, next_pixel_y,  0.5);
            D_triplets.emplace_back(2 * curr_pixel + 1, prev_pixel_y, -0.5);
            
            deltas[2*curr_pixel  ] = normals[3*curr_pixel  ];
            deltas[2*curr_pixel+1] = normals[3*curr_pixel+1];
        }
    }

    Eigen::SparseMatrix<float> D(2*n_pixels, n_pixels);
    D.setFromTriplets(D_triplets.begin(), D_triplets.end());

    Eigen::SparseMatrix<float> A = D.transpose() * D;

    std::cout << "Factor\n";
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<float>> solver(A);
    if (solver.info() != Eigen::Success) {
        std::cerr << "Unable to factor matrix!\n";
        return Eigen::VectorXf::Zero(n_pixels);
    }

    std::cout << "Solve\n";
    return solver.solve(D.transpose() * deltas);
}



