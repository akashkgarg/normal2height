
#include <iostream>
#include <fstream>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include<Eigen/SparseQR>
#include<Eigen/IterativeLinearSolvers>

using VecXb = Eigen::Matrix<char, Eigen::Dynamic, 1>;


// Writes a grayscale PGM
template <typename Derived>
void write_pgm(const std::string& ppm_file,
                int width, int height,
               const Eigen::MatrixBase<Derived>& data)
{
    std::ofstream out(ppm_file);//, std::ios::binary);
    if (out) {
        // Convert floats in (0,1) to bytes (-128, 127)
        const VecXb bytes = ((data * 255.0f).array() - 128.0f).matrix().template cast<char>();
        const char mn = bytes.minCoeff();
        const char mx = bytes.maxCoeff();
        std::cout << "Mn/mx: " << int(mn) << " " << int(mx) << "\n";

        // Header
        out <<  "P2 " << width << " " << height << " 255\n";
        //out <<  "P5\n" << width << " " << height << "\n255\n";
        for (int i=0; i<bytes.size(); ++i) {
            out << int(bytes[i])+128 << " ";
        }
        //out.write((const char*)bytes.data(), width * height);
        out.close();
    }
}

VecXb read_ppm(const std::string& ppm_file,
                        int& width, int& height)
{
    std::ifstream in(ppm_file, std::ios::binary);
    if (in) {
        std::string format;
        in >> format;

        if (format != "P6") {
            std::cerr << "Only read P6 for now.\n";
            return VecXb();
        }

        int max_val;
        in >> width >> height >> max_val;
        in.get();
        std::cout << width << "; " << height << "; " << max_val << "\n";

        VecXb bytes(width * height * 3);
        in.read((char*)bytes.data(), width * height * 3);

        return bytes;
    }

    return VecXb();
}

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
                deltas[curr_pixel] += normals[3*next_pixel_x] - normals[3*prev_pixel_x];
            }
            //if (y + 1 < height && y - 1 >= 0)
            {
                deltas[curr_pixel] += normals[3*next_pixel_y+1] - normals[3*prev_pixel_y+1];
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



int main(int argv, char** argc)
{
    if (argv < 3) {
        std::cerr << "Usage: " << argc[0] << " in_file.ppm out_file.pgm\n";
        return 1;
    }
    
    const std::string  in_ppm = argc[1];
    const std::string out_pgm = argc[2];

    int width, height;
    VecXb bytes = read_ppm(in_ppm, width, height);

    // Convert bytes (-128, 127) to floats (-1.0, 1.0)
    Eigen::VectorXf normals = (((bytes.cast<float>().array() + 128.0f) / 255.0f) - 0.5f).matrix() * 2.0;
    for (int i=0; i<width*height; ++i) {
        normals.segment<3>(3*i).normalize();
    }
    std::cout << normals.head<3>().transpose() << "; " << normals.segment<3>(300).transpose() << "\n";

    Eigen::VectorXf heights = normalsToHeightField2(normals, width, height);
    std::cout << "Solve finished\n";

    const float mn = heights.minCoeff();
    const float mx = heights.maxCoeff();
    std::cout << mn << "; " << mx << "\n";

    std::cout << "Write out\n";
    write_pgm(out_pgm, width, height, (heights.array() - mn).matrix() / (mx - mn));

    return 0;
}
