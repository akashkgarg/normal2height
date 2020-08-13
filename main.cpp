
#include <iostream>
#include <fstream>

#include <Eigen/Core>

#include "laplacian.h"

using VecXb = Eigen::Matrix<unsigned char, Eigen::Dynamic, 1>;


// Writes a grayscale PGM
template <typename Derived>
void write_pgm(const std::string& ppm_file,
                int width, int height,
               const Eigen::MatrixBase<Derived>& data)
{
    std::ofstream out(ppm_file);//, std::ios::binary);
    if (out) {
        // Convert floats in (0,1) to ints (0,255)
        const Eigen::VectorXi bytes = (data * 255.0f).template cast<int>();
        const int mn = bytes.minCoeff();
        const int mx = bytes.maxCoeff();
        std::cout << "Mn/mx: " << int(mn) << " " << int(mx) << "\n";

        // Header
        out <<  "P2 " << width << " " << height << " 255\n";
        //out <<  "P5\n" << width << " " << height << "\n255\n";
        for (int i=0; i<bytes.size(); ++i) {
            out << int(bytes[i]) << " ";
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

    // Convert bytes (0, 255) to floats (-1.0, 1.0)
    Eigen::VectorXf normals = ((bytes.cast<float>() / 255.0f).array() - 0.5f).matrix() * 2.0f;
    for (int i=0; i<width*height; ++i) {
        normals.segment<3>(3*i).normalize();
    }
    std::cout << normals.head<3>().transpose() << "; " << normals.segment<3>(300).transpose() << "\n";
    //for (int i=0; i<width*height; ++i) {
    //    std::cout << normals.segment<3>(3*i).transpose() << "\n";
    //}

    Eigen::VectorXf heights = normalsToHeightField2(normals, width, height);
    std::cout << "Solve finished\n";

    const float mn = heights.minCoeff();
    const float mx = heights.maxCoeff();
    std::cout << mn << "; " << mx << "\n";

    std::cout << "Write out\n";
    write_pgm(out_pgm, width, height, (heights.array() - mn).matrix() / (mx - mn));

    return 0;
}
