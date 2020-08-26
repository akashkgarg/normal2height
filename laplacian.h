#pragma once

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/Sparse>

#include <cmath>
#include <iostream>


// Hilbert space-filling curve
//
//rotate/flip a quadrant appropriately
void rot(int n, int *x, int *y, int rx, int ry) {
    if (ry == 0) {
        if (rx == 1) {
            *x = n-1 - *x;
            *y = n-1 - *y;
        }

        //Swap x and y
        int t  = *x;
        *x = *y;
        *y = t;
    }
}

//convert d to (x,y)
void d2xy(int n, int d, int *x, int *y) {
    int rx, ry, s, t=d;
    *x = *y = 0;
    for (s=1; s<n; s*=2) {
        rx = 1 & (t/2);
        ry = 1 & (t ^ rx);
        rot(s, x, y, rx, ry);
        *x += s * rx;
        *y += s * ry;
        t /= 4;
    }
}


// Returns a height field of 1 float per pixel
template <typename Derived>
Eigen::VectorXf normalsToHeightField(const Eigen::MatrixBase<Derived>& normals,
        int width, int height)
{
    const int n_pixels = width * height;

    std::vector<float> weights(n_pixels);

    for (int x=0; x<width; ++x) {
        const int prev_x = x == 0 ? width - 1 : x - 1;
        const int next_x = x == (width - 1) ? 0 : x + 1;
        
        for (int y=0; y<height; ++y) {
            const int curr_pixel = height * x + y;
            
            const int prev_y = y == 0 ? height - 1 : y - 1;
            const int next_y = y == (height - 1) ? 0 : y + 1;

            const int prev_pixel_x = height * prev_x + y;
            const int next_pixel_x = height * next_x + y;
            const int prev_pixel_y = height * x + prev_y;
            const int next_pixel_y = height * x + next_y;

            float dnx_dv = normals.col(next_pixel_y)[0] - normals.col(prev_pixel_y)[0];
            float dny_du = normals.col(next_pixel_x)[1] - normals.col(prev_pixel_x)[1];

            //weights[curr_pixel] = 1.0f - std::log(std::fabs(dny_du - dnx_dv) + 1.0f);
            weights[curr_pixel] = 1.0f;
        }
    }

    //float mx = *std::max_element(weights.begin(), weights.end());
    //float mn = *std::min_element(weights.begin(), weights.end());

    //for (float& w : weights) {
    //    w = (w - mn) / (mx - mn);
    //}

    std::cout << "Compute coeffs\n";
    std::vector<Eigen::Triplet<float>> L_triplets;
    L_triplets.reserve(5 * n_pixels);

    Eigen::VectorXf deltas(n_pixels);

    for (int x=0; x<width; ++x) {
        const int prev_x = x == 0 ? width - 1 : x - 1;
        const int next_x = x == (width - 1) ? 0 : x + 1;
        
        for (int y=0; y<height; ++y) {
            const int curr_pixel = height * x + y;
            const int prev_y = y == 0 ? height - 1 : y - 1;
            const int next_y = y == (height - 1) ? 0 : y + 1;

            const int prev_pixel_x = height * prev_x + y;
            const int next_pixel_x = height * next_x + y;
            const int prev_pixel_y = height * x + prev_y;
            const int next_pixel_y = height * x + next_y;

            float ws_sum = weights[prev_pixel_x] + weights[next_pixel_x] +
                           weights[prev_pixel_y] + weights[next_pixel_y];
            
            L_triplets.emplace_back(curr_pixel, curr_pixel, ws_sum);
            //L_triplets.emplace_back(curr_pixel, curr_pixel, -4.0f);

            //if (x - 1 >= 0)
            {
                L_triplets.emplace_back(curr_pixel, prev_pixel_x, -weights[prev_pixel_x]);
                //L_triplets.emplace_back(curr_pixel, prev_pixel_x, 1.0f);
            }
            //if (x + 1 < width)
            {
                L_triplets.emplace_back(curr_pixel, next_pixel_x, -weights[next_pixel_x]);
                //L_triplets.emplace_back(curr_pixel, next_pixel_x, 1.0f);
            }

            //if (y - 1 >= 0)
            {
                L_triplets.emplace_back(curr_pixel, prev_pixel_y, -weights[prev_pixel_y]);
                //L_triplets.emplace_back(curr_pixel, prev_pixel_y, 1.0f);
            }
            //if (y + 1 < height)
            {
                L_triplets.emplace_back(curr_pixel, next_pixel_y, -weights[next_pixel_y]);
                //L_triplets.emplace_back(curr_pixel, next_pixel_y, 1.0f);
            }

            deltas[curr_pixel] = 0.0;
            //if (x + 1 < width && x - 1 >= 0)
            {
                //deltas[curr_pixel] += normals[3*next_pixel_x] - normals[3*curr_pixel];
                deltas[curr_pixel] += normals.col(next_pixel_x)[0] * (weights[next_pixel_x]) -
                                      normals.col(prev_pixel_x)[0] * (weights[prev_pixel_x]);
            }
            //if (y + 1 < height && y - 1 >= 0)
            {
                //deltas[curr_pixel] += normals[3*next_pixel_y+1] - normals[3*curr_pixel+1];
                deltas[curr_pixel] += normals.col(next_pixel_y)[1] * (weights[next_pixel_y]) -
                                      normals.col(prev_pixel_y)[1] * (weights[prev_pixel_y]);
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


Eigen::VectorXf normalsToHeightFieldIterative(const Eigen::Matrix3Xf& normals,
        int width, int height,
        const Eigen::MatrixXf& input)
{
    //auto idx = [&](int x, int y) {
    //    return height * x + y;
    //};
    auto idx = [&](int x, int y) {
        int ex  = x < 0 ? width - 1 : (x > width - 1 ? width - 1 : x);
        int why = y < 0 ? height - 1 : (y > height - 1 ? height - 1 : y);
        return height * ex + why;
    };



    Eigen::VectorXf heights1 = input;
    Eigen::VectorXf heights2 = input;
    Eigen::VectorXf heights3 = input;
    Eigen::VectorXf heights4 = input;

    // Start at top-left, scan rows
    for (int x=1; x<width; ++x) {
        heights1[idx(x,0)] = heights1[idx(x-1,0)] + normals.col(idx(x-1,0))[0];
    }
    for (int y=1; y<height; ++y) {
        heights1[idx(0,y)] = heights1[idx(0,y-1)] + normals.col(idx(0,y-1))[1];
    }
    for (int y=1; y<height; ++y) {
        for (int x=1; x<width; ++x) {
            heights1[idx(x,y)] = (heights1[idx(x,y-1)] + heights1[idx(x-1,y)] +
                                    normals.col(idx(x-1,y))[0] + normals.col(idx(x,y-1))[1]) * 0.5f;
        }
    }

    for (int x=width-2; x>=0; --x) {
        heights2[idx(x,0)] = heights2[idx(x+1,0)] - normals.col(idx(x+1,0))[0];
    }
    for (int y=1; y<height; ++y) {
        heights2[idx(0,y)] = heights2[idx(0,y-1)] + normals.col(idx(0,y-1))[1];
    }
    for (int y=1; y<height; ++y) {
        for (int x=width-2; x>=0; --x) {
            heights2[idx(x,y)] = (heights2[idx(x,y-1)] + heights2[idx(x+1,y)] -
                                    normals.col(idx(x+1,y))[0] + normals.col(idx(x,y-1))[1]) * 0.5f;
        }
    }

    for (int x=1; x<width; ++x) {
        heights3[idx(x,0)] = heights3[idx(x-1,0)] + normals.col(idx(x-1,0))[0];
    }
    for (int y=height-2; y>=0; --y) {
        heights3[idx(0,y)] = heights3[idx(0,y+1)] - normals.col(idx(0,y+1))[1];
    }
    for (int y=height-2; y>=0; --y) {
        for (int x=1; x<width; ++x) {
            heights3[idx(x,y)] = (heights3[idx(x,y+1)] + heights3[idx(x-1,y)] +
                                normals.col(idx(x-1,y))[0] - normals.col(idx(x,y+1))[1]) * 0.5f;
        }
    }
    
    for (int x=width-2; x>=0; --x) {
        heights4[idx(x,0)] = heights4[idx(x+1,0)] - normals.col(idx(x+1,0))[0];
    }
    for (int y=height-2; y>=0; --y) {
        heights4[idx(0,y)] = heights4[idx(0,y+1)] - normals.col(idx(0,y+1))[1];
    }
    for (int y=height-2; y>=0; --y) {
        for (int x=width-2; x>=0; --x) {
            heights4[idx(x,y)] = (heights4[idx(x,y+1)] + heights4[idx(x+1,y)] -
                                normals.col(idx(x+1,y))[0] - normals.col(idx(x,y+1))[1]) * 0.5f;
        }
    }

    /*
    Eigen::VectorXf h_avg = (heights1 + heights2 + heights3 + heights4) * 0.25f;

    Eigen::VectorXf heights = Eigen::VectorXf::Zero(width * height);

    for (int y=0; y<height; ++y) {
        for (int x=0; x<width; ++x) {
            heights[idx(x,y)] = (
                    h_avg[idx(x-1,y)] + normals.col(idx(x-1,y))[0] +
                    h_avg[idx(x,y-1)] + normals.col(idx(x,y-1))[1] +
                    h_avg[idx(x+1,y)] - normals.col(idx(x+1,y))[0] +
                    h_avg[idx(x,y+1)] - normals.col(idx(x,y+1))[1]
                    ) * 0.25f;
        }
    }
    */

    /*
    for (int y=0; y<height; ++y) {
        for (int x=0; x<width; ++x) {
            const int curr_pixel = height * x + y;

            if (x == 0) {
                if (y > 0) {
                    heights1[curr_pixel] = heights1[curr_pixel - 1] + normals.col(curr_pixel)[1];
                }
                continue;
            }

            const int prev_pixel_x = height * (x - 1) + y;
            heights1[curr_pixel] = heights1[prev_pixel_x] + normals.col(curr_pixel)[0];
        }
    }

    // Bottom-right, scan cols
    for (int x=0; x<width; ++x) {
        for (int y=height-1; y>=0; --y) {
            const int prev_y = y == height - 1 ? 0 : y + 1;
            const int curr_pixel = height * x + y;
            const int prev_pixel_y = height * x + prev_y;

            heights2[curr_pixel] = normals.col(curr_pixel)[1] + heights2[prev_pixel_y];
        }
    }

    // Top-right, scan rows
    for (int y=0; y<height; ++y) {
        for (int x=width-1; x>=0; --x) {
            const int prev_x = x == width - 1 ? 0 : x + 1;
            const int curr_pixel   = height * x + y;
            const int prev_pixel_x = height * prev_x + y;

            heights[curr_pixel] = normals.col(curr_pixel)[0] + heights[prev_pixel_x];
        }
    }

    // Bottom-left, scan cols
    for (int x=0; x<width; ++x) {
        for (int y=0; y<width; ++y) {
            const int prev_y = y == 0 ? width - 1 : y - 1;
            const int curr_pixel = height * x + y;
            const int prev_pixel_y = height * x + prev_y;

            heights[curr_pixel] = normals.col(curr_pixel)[1] + heights[prev_pixel_y];
        }
    }
    */

    Eigen::VectorXf heights = (heights1 + heights2 + heights3 + heights4);
    return heights;
}

// Initialize boundaries, then do a 1-pixel poisson solve, i.e., central diff scheme
// between its 4 neighbors
template <typename Derived>
Eigen::VectorXf normalsToHeightFieldIterative2(const Eigen::MatrixBase<Derived>& normals,
        int width, int height)
{
    auto idx = [&](int x, int y) {
        int ex  = x < 0 ? width - 1 : (x > width - 1 ? width - 1 : x);
        int why = y < 0 ? height - 1 : (y > height - 1 ? height - 1 : y);
        return height * ex + why;
    };

    Eigen::VectorXf heights1 = Eigen::VectorXf::Zero(width * height);
    Eigen::VectorXf heights2 = Eigen::VectorXf::Zero(width * height);
    Eigen::VectorXf heights3 = Eigen::VectorXf::Zero(width * height);
    Eigen::VectorXf heights4 = Eigen::VectorXf::Zero(width * height);

    // Initialize the boundaries so the only DOF is the top-left pixel
    //for (int x=1; x<width; ++x) {
    //    heights1[idx(x,0)] = heights1[idx(x-1,0)] + normals.col(idx(x-1,0))[0];
    //}
    //for (int y=1; y<height; ++y) {
    //    heights1[idx(width-1,y)] = heights1[idx(width-1,y-1)] + normals.col(idx(width-1,y-1))[1];
    //}
    //for (int x=width-2; x>=0; --x) {
    //    heights1[idx(x,height-1)] = heights1[idx(x+1,height-1)] - normals.col(idx(x+1,height-1))[0];
    //}
    //for (int y=height-2; y>=0; --y) {
    //    heights1[idx(0,y)] = heights1[idx(0,y+1)] - normals.col(idx(0,y+1))[1];
    //}

    for (int iter=0; iter<100; ++iter) {

    for (int y=0; y<height; ++y) {
        for (int x=0; x<width; ++x) {
            heights1[idx(x,y)] = (
                    heights1[idx(x-1,y)] - normals.col(idx(x-1,y))[0] +
                    heights1[idx(x,y-1)] - normals.col(idx(x,y-1))[1] +
                    heights1[idx(x+1,y)] + normals.col(idx(x+1,y))[0] +
                    heights1[idx(x,y+1)] + normals.col(idx(x,y+1))[1]
                    ) * 0.25f;
        }
    }
    }

    Eigen::VectorXf heights = (heights1 + heights2 + heights3 + heights4);
    return heights;
}


// Randomly sample pixels for some large amount of time
template <typename Derived>
Eigen::VectorXf normalsToHeightFieldIterative3(const Eigen::MatrixBase<Derived>& normals,
        int width, int height)
{
    srand(time(nullptr));

    auto idx = [&](int x, int y) {
        int ex  = x < 0 ? width - 1 : (x > width - 1 ? width - 1 : x);
        int why = y < 0 ? height - 1 : (y > height - 1 ? height - 1 : y);
        return height * ex + why;
    };

    Eigen::VectorXf heights = Eigen::VectorXf::Zero(width * height);

    const int n_iters = width * height * 100;

    int prev_x = rand() % width;
    int prev_y = rand() % height;

    for (int iter=0; iter<n_iters; ++iter) {

        int curr_x = prev_x;
        int curr_y = prev_y;

        int sign_x = 1;
        int sign_y = 1;

        int path = rand() % 4;
        if (path == 0) {
            curr_x++;
            sign_x = -1;
            if (curr_x > width - 1) {
                curr_x = 0;
            }
        } else if (path == 1) {
            curr_x--;
            if (curr_x < 0) {
                curr_x = width - 1;
            }
        } else if (path == 2) {
            curr_y++;
            sign_y = -1;
            if (curr_y > height - 1) {
                curr_y = 0;
            }
        } else if (path == 3) {
            curr_y--;
            if (curr_y < 0) {
                curr_y = height - 1;
            }
        }

        int x = curr_x;
        int y = curr_y;

        int which = prev_x == curr_x ? 1 : 0;

        heights[idx(curr_x,curr_y)] = 
                heights[idx(curr_x,prev_y)] + normals.col(idx(prev_x,prev_y))[which] * sign_x * sign_y;

        //heights[idx(curr_x,curr_y)] = (
        //        heights[idx(curr_x,prev_y)] + normals.col(idx(curr_x,prev_y))[1] * sign_y +
        //        heights[idx(prev_x,curr_y)] + normals.col(idx(prev_x,curr_y))[0] * sign_x
        //        ) * 0.5f;

        prev_x = curr_x;
        prev_y = curr_y;
    }

    return heights;
}

template <typename Derived>
Eigen::VectorXf normalsToHeightFieldIterative4(const Eigen::MatrixBase<Derived>& normals,
        int width, int height)
{
    auto idx = [&](int x, int y) {
        int ex  = x < 0 ? width - 1 : (x > width - 1 ? width - 1 : x);
        int why = y < 0 ? height - 1 : (y > height - 1 ? height - 1 : y);
        return height * ex + why;
    };

    Eigen::VectorXf heights1 = Eigen::VectorXf::Zero(width * height);
    Eigen::VectorXf heights2 = Eigen::VectorXf::Zero(width * height);
    Eigen::VectorXf heights3 = Eigen::VectorXf::Zero(width * height);

    // Initialize the boundaries so the only DOF is the top-left pixel
    for (int x=1; x<width; ++x) {
        heights1[idx(x,0)] = heights1[idx(x-1,0)] + normals.col(idx(x-1,0))[0];
    }
    for (int y=1; y<height; ++y) {
        heights1[idx(width-1,y)] = heights1[idx(width-1,y-1)] + normals.col(idx(width-1,y-1))[1];
    }
    for (int x=width-2; x>=0; --x) {
        heights1[idx(x,height-1)] = heights1[idx(x+1,height-1)] - normals.col(idx(x+1,height-1))[0];
    }
    for (int y=height-2; y>=0; --y) {
        heights1[idx(0,y)] = heights1[idx(0,y+1)] - normals.col(idx(0,y+1))[1];
    }

    //heights2 = heights1;
    //heights3 = heights1;

    for (int d=1; d<width * height; ++d) {
        int x, y;
        d2xy(width, d, &x, &y);

        int prev_x, prev_y;
        d2xy(width, d-1, &prev_x, &prev_y);
        
        int sign_x = (prev_x > x) ? -1 : 1;
        int sign_y = (prev_y > y) ? -1 : 1;

        int which = prev_x != x ? 0 : 1;
        int sign  = which == 0 ? sign_x : sign_y;
        
        heights1[idx(x,y)] = heights1[idx(prev_x,prev_y)] + normals.col(idx(prev_x,prev_y))[which] * sign;
    }

    for (int d=1; d<width * height; ++d) {
        int x, y;
        d2xy(width, d, &x, &y);
        y = height - 1 - y;

        int prev_x, prev_y;
        d2xy(width, d-1, &prev_x, &prev_y);
        prev_y = height - 1 - prev_y;
        
        int sign_x = (prev_x > x) ? -1 : 1;
        int sign_y = (prev_y > y) ? -1 : 1;

        int which = prev_x != x ? 0 : 1;
        int sign  = which == 0 ? sign_x : sign_y;
        
        heights1[idx(x,y)] = heights1[idx(prev_x,prev_y)] + normals.col(idx(prev_x,prev_y))[which] * sign;
    }

    for (int d=1; d<width * height; ++d) {
        int x, y;
        d2xy(width, d, &x, &y);
        x = width - 1 - x;

        int prev_x, prev_y;
        d2xy(width, d-1, &prev_x, &prev_y);
        prev_x = width - 1 - prev_x;
        
        int sign_x = (prev_x > x) ? -1 : 1;
        int sign_y = (prev_y > y) ? -1 : 1;

        int which = prev_x != x ? 0 : 1;
        int sign  = which == 0 ? sign_x : sign_y;
        
        heights1[idx(x,y)] = heights1[idx(prev_x,prev_y)] + normals.col(idx(prev_x,prev_y))[which] * sign;
    }

    /*
    for (int d=1; d<width * height; ++d) {
        int x, y;
        d2xy(width, d, &x, &y);
        y = height - 1 - y;

        int prev_x, prev_y;
        d2xy(width, d-1, &prev_x, &prev_y);
        prev_y = height - 1 - prev_y;
        
        int sign_x = (prev_x > x) ? -1 : 1;
        int sign_y = (prev_y > y) ? -1 : 1;

        int which = prev_x != x ? 0 : 1;
        int sign  = which == 0 ? sign_x : sign_y;
        
        heights1[idx(x,y)] = heights1[idx(prev_x,prev_y)] + normals.col(idx(prev_x,prev_y))[which] * sign;
    }
    */

    /*
    for (int d=1; d<width * height; ++d) {
        int x, y;
        d2xy(width, d, &x, &y);
        x = width - 1 - x;
        y = height - 1 - y;

        int prev_x, prev_y;
        d2xy(width, d-1, &prev_x, &prev_y);
        prev_x =  width - 1 - prev_x;
        prev_y = height - 1 - prev_y;

        int sign_x = (prev_x > x) ? -1 : 1;
        int sign_y = (prev_y > y) ? -1 : 1;

        int which = prev_x != x ? 0 : 1;
        int sign = which == 0 ? sign_x : sign_y;

        heights2[idx(x,y)] = heights2[idx(prev_x,prev_y)] + normals.col(idx(prev_x,prev_y))[which] * sign;

        //heights[idx(x,y)] = (
        //        heights[idx(x,prev_y)] + normals.col(idx(x,prev_y))[1] * sign_y +
        //        heights[idx(prev_x,y)] + normals.col(idx(prev_x,y))[0] * sign_x
        //        ) * 0.5f;
    }

    for (int d=1; d<width * height; ++d) {
        int x, y;
        d2xy(width, d, &y, &x);

        int prev_x, prev_y;
        d2xy(width, d-1, &prev_y, &prev_x);

        int sign_x = (prev_x > x) ? -1 : 1;
        int sign_y = (prev_y > y) ? -1 : 1;

        int which = prev_x != x ? 0 : 1;
        int sign = which == 0 ? sign_x : sign_y;

        heights3[idx(x,y)] = heights3[idx(prev_x,prev_y)] + normals.col(idx(prev_x,prev_y))[which] * sign;

        //heights[idx(x,y)] = (
        //        heights[idx(x,prev_y)] + normals.col(idx(x,prev_y))[1] * sign_y +
        //        heights[idx(prev_x,y)] + normals.col(idx(prev_x,y))[0] * sign_x
        //        ) * 0.5f;
    }
    */

    return heights1 + heights2 + heights3;
}


template <typename Derived>
Eigen::VectorXf normalsToHeightFieldIterativeWarmUp(const Eigen::MatrixBase<Derived>& normals,
        int width, int height)
{
    Eigen::VectorXf in_heights = normalsToHeightField(normals, width, height);

    //auto idx = [&](int x, int y) {
    //    return height * x + y;
    //};
    auto idx = [&](int x, int y) {
        int ex  = x < 0 ? width - 1 : (x > width - 1 ? width - 1 : x);
        int why = y < 0 ? height - 1 : (y > height - 1 ? height - 1 : y);
        return height * ex + why;
    };

    Eigen::VectorXf heights1 = in_heights;
    Eigen::VectorXf heights2 = heights1;
    Eigen::VectorXf heights3 = heights1;
    Eigen::VectorXf heights4 = heights1;

    //Eigen::VectorXf heights1 = Eigen::VectorXf::Zero(width * height);
    //Eigen::VectorXf heights2 = Eigen::VectorXf::Zero(width * height);
    //Eigen::VectorXf heights3 = Eigen::VectorXf::Zero(width * height);
    //Eigen::VectorXf heights4 = Eigen::VectorXf::Zero(width * height);

    // Start at top-left, scan rows
    //for (int x=1; x<width; ++x) {
    //    heights1[idx(x,0)] = heights1[idx(x-1,0)] + normals.col(idx(x-1,0))[0];
    //}
    //for (int y=1; y<height; ++y) {
    //    heights1[idx(0,y)] = heights1[idx(0,y-1)] + normals.col(idx(0,y-1))[1];
    //}
    for (int y=0; y<height; ++y) {
        for (int x=0; x<width; ++x) {
            heights1[idx(x,y)] = (heights1[idx(x,y-1)] + heights1[idx(x-1,y)] +
                                    normals.col(idx(x-1,y))[0] + normals.col(idx(x,y-1))[1]) * 0.5f;
        }
    }

    //for (int x=width-2; x>=0; --x) {
    //    heights2[idx(x,0)] = heights2[idx(x+1,0)] - normals.col(idx(x+1,0))[0];
    //}
    //for (int y=1; y<height; ++y) {
    //    heights2[idx(0,y)] = heights2[idx(0,y-1)] + normals.col(idx(0,y-1))[1];
    //}
    for (int y=0; y<height; ++y) {
        for (int x=width-1; x>=0; --x) {
            heights2[idx(x,y)] = (heights2[idx(x,y-1)] + heights2[idx(x+1,y)] -
                                    normals.col(idx(x+1,y))[0] + normals.col(idx(x,y-1))[1]) * 0.5f;
        }
    }

    //for (int x=1; x<width; ++x) {
    //    heights3[idx(x,0)] = heights3[idx(x-1,0)] + normals.col(idx(x-1,0))[0];
    //}
    //for (int y=height-2; y>=0; --y) {
    //    heights3[idx(0,y)] = heights3[idx(0,y+1)] - normals.col(idx(0,y+1))[1];
    //}
    for (int y=height-1; y>=0; --y) {
        for (int x=0; x<width; ++x) {
            heights3[idx(x,y)] = (heights3[idx(x,y+1)] + heights3[idx(x-1,y)] +
                                normals.col(idx(x-1,y))[0] - normals.col(idx(x,y+1))[1]) * 0.5f;
        }
    }
    
    //for (int x=width-2; x>=0; --x) {
    //    heights4[idx(x,0)] = heights4[idx(x+1,0)] - normals.col(idx(x+1,0))[0];
    //}
    //for (int y=height-2; y>=0; --y) {
    //    heights4[idx(0,y)] = heights4[idx(0,y+1)] - normals.col(idx(0,y+1))[1];
    //}
    for (int y=height-1; y>=0; --y) {
        for (int x=width-1; x>=0; --x) {
            heights4[idx(x,y)] = (heights4[idx(x,y+1)] + heights4[idx(x+1,y)] -
                                normals.col(idx(x+1,y))[0] + normals.col(idx(x,y+1))[1]) * 0.5f;
        }
    }

    Eigen::VectorXf heights = (heights1 + heights2 + heights3 + heights4);
    return heights;
    
    /*
    Eigen::VectorXf heights = in_heights;

    for (int y=0; y<height; ++y) {
        for (int x=0; x<width; ++x) {
            heights[idx(x,y)] = (
                    heights[idx(x-1,y)] + normals.col(idx(x-1,y))[0] +
                    heights[idx(x,y-1)] + normals.col(idx(x,y-1))[1] +
                    heights[idx(x+1,y)] - normals.col(idx(x+1,y))[0] +
                    heights[idx(x,y+1)] - normals.col(idx(x,y+1))[1]
                    ) * 0.25f;
        }
    }
    */
    
    /*
    Eigen::VectorXf heights = in_heights;

    const int n_iters = width * height * 10;

    int prev_x = rand() % width;
    int prev_y = rand() % height;

    for (int iter=0; iter<n_iters; ++iter) {

        int curr_x = prev_x;
        int curr_y = prev_y;

        int sign_x = 1;
        int sign_y = 1;

        int path = rand() % 4;
        if (path == 0) {
            curr_x++;
            sign_x = -1;
            if (curr_x > width - 1) {
                curr_x = 0;
            }
        } else if (path == 1) {
            curr_x--;
            if (curr_x < 0) {
                curr_x = width - 1;
            }
        } else if (path == 2) {
            curr_y++;
            sign_y = -1;
            if (curr_y > height - 1) {
                curr_y = 0;
            }
        } else if (path == 3) {
            curr_y--;
            if (curr_y < 0) {
                curr_y = height - 1;
            }
        }

        int x = curr_x;
        int y = curr_y;

        int which = prev_x == curr_x ? 1 : 0;

        heights[idx(curr_x,curr_y)] = 
                heights[idx(curr_x,prev_y)] + normals.col(idx(prev_x,prev_y))[which] * sign_x * sign_y;

        //heights[idx(curr_x,curr_y)] = (
        //        heights[idx(curr_x,prev_y)] + normals.col(idx(curr_x,prev_y))[1] * sign_y +
        //        heights[idx(prev_x,curr_y)] + normals.col(idx(prev_x,curr_y))[0] * sign_x
        //        ) * 0.5f;

        prev_x = curr_x;
        prev_y = curr_y;
    }
    */

    return heights;
}


Eigen::VectorXf normalsToHeightFieldIterativeER(const Eigen::Matrix3Xf& normals,
        const Eigen::Matrix2Xf& mask,
        int width, int height,
        const Eigen::MatrixXf& input)
{
    auto idx = [&](int x, int y) {
        int ex  = x < 0 ? width - 1 : (x > width - 1 ? width - 1 : x);
        int why = y < 0 ? height - 1 : (y > height - 1 ? height - 1 : y);
        return height * ex + why;
    };

    std::cout << "\tInput: " << input.size() << "\n";
    std::cout << "\tNormals: " << normals.cols() << "\n";
    std::cout << "\tSize: " << width << " x " << height << " = " << (width*height) << "\n";
    
    //Eigen::VectorXf heights = normalsToHeightField(normals, width, height);
    Eigen::VectorXf heights1 = input;
    Eigen::VectorXf heights2 = input;

    for (int iter=0; iter<100; ++iter) {

        Eigen::VectorXf&  in_heights = iter % 2 == 0 ? heights1 : heights2;
        Eigen::VectorXf& out_heights = iter % 2 == 0 ? heights2 : heights1;

        /*
    for (int x=0; x<width; ++x) {
        for (int y=0; y<height; ++y) {
            const int curr_pixel = idx(x, y);

            const float h = in_heights[curr_pixel];
            Eigen::Vector3f n = normals.col(curr_pixel);
            n.x() *= -1.0f;
            n.y() *= -1.0f;
            float offset = 0.0f;

            for (int w=-1; w<=1; ++w) {
                for (int h=-1; h<=1; ++h) {
                    if (!(w == 0 && h == 0)) {
                        const float h_curr = in_heights[idx(x+w,y+h)];
                        Eigen::Vector3f n_curr = normals.col(idx(x+w, y+h));
                        n_curr.x() *= -1.0f;
                        n_curr.y() *= -1.0f;

                        Eigen::Vector3f rel_normal = (n + n_curr).normalized();
                        //rel_normal.y() *= -1.0f; // ???

                        Eigen::Vector3f ortho = Eigen::Vector3f(h, -w, 0.0f).normalized();

                        Eigen::Vector3f rel = rel_normal.cross(ortho);
                        float rel_mag = rel.norm();
                        float synth_rel = h - h_curr;

                        float len = std::sqrt(w * w + h * h);
                        if (rel_mag > 1.0e-8) {
                        rel.z() /= rel_mag;
                        }
                        rel.z() *= -len; // * temp => height scaling

                        float delta = rel.z() - synth_rel;
                        offset += delta;
                    }
                }
            }

            out_heights[curr_pixel] = offset / 8.0f;
        }
    }
    */

    for (int y=0; y<height; ++y) {
        for (int x=0; x<width; ++x) {
            int i = idx(x, y);
            int ix0 = idx(x-1, y);
            int ix1 = idx(x+1, y);
            int iy0 = idx(x, y-1);
            int iy1 = idx(x, y+1);

            const float ws_sum = mask(0, ix0) + mask(1, iy0) + mask(0, i) + mask(1, i);
            if (ws_sum < 1.0e-8) {
                out_heights[idx(x,y)] = (
                        in_heights[idx(x-1,y)] - normals.col(idx(x-1,y))[0] +
                        in_heights[idx(x,y-1)] - normals.col(idx(x,y-1))[1] +
                        in_heights[idx(x+1,y)] + normals.col(idx(x+1,y))[0] +
                        in_heights[idx(x,y+1)] + normals.col(idx(x,y+1))[1]
                        ) * 0.25f;
            } else {
                out_heights[i] = (in_heights[idx(x-1,y)] - normals.col(idx(x-1,y))[0]) * mask(0, ix0);
                out_heights[i] += (in_heights[idx(x,y-1)] - normals.col(idx(x,y-1))[1]) * mask(1, iy0);
                out_heights[i] += (in_heights[idx(x+1,y)] + normals.col(idx(x+1,y))[0]) * mask(0, i);
                out_heights[i] += (in_heights[idx(x,y+1)] + normals.col(idx(x,y+1))[1]) * mask(1, i);
                out_heights[i] /= ws_sum;
            }
        }
    }


    }

    return heights2;
}


