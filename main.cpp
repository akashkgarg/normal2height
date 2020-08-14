
#include <iostream>
#include <fstream>

#include <Eigen/Core>

#include "laplacian.h"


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

Eigen::VectorXi read_ppm(const std::string& ppm_file,
                        int& width, int& height)
{
    std::ifstream in(ppm_file);
    if (in) {
        std::string format;
        in >> format;

        if (format != "P3") {
            std::cerr << "Only read P3 for now.\n";
            return Eigen::VectorXi();
        }

        int max_val;
        in >> width >> height >> max_val;
        in.get();
        std::cout << width << "; " << height << "; " << max_val << "\n";

        Eigen::VectorXi input(width * height * 3);
        for (int i=0; i<width*height*3; ++i) {
            in >> input[i];
        }
        //in.read((char*)bytes.data(), width * height * 3);

        return input;
    }

    return Eigen::VectorXi();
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
    Eigen::VectorXi rgb = read_ppm(in_ppm, width, height);

    // Convert bytes (0, 255) to floats (-1.0, 1.0)
    Eigen::VectorXf normals = ((rgb.cast<float>() / 255.0f).array() - 0.5f).matrix() * 2.0f;
    for (int i=0; i<width*height; ++i) {
        normals.segment<3>(3*i).normalize();
    }
    std::cout << normals.head<3>().transpose() << "; " << normals.segment<3>(300).transpose() << "\n";
    //for (int i=0; i<width*height; ++i) {
    //    std::cout << normals.segment<3>(3*i).transpose() << "\n";
    //}

    Eigen::VectorXf heights = normalsToHeightField(normals, width, height);
    std::cout << "Solve finished\n";

    const float mn = heights.minCoeff();
    const float mx = heights.maxCoeff();
    std::cout << mn << "; " << mx << "\n";

    std::cout << "Write out\n";
    write_pgm(out_pgm, width, height, (heights.array() - mn).matrix() / (mx - mn));

    return 0;
}
