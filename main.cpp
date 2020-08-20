
#include <iostream>
#include <fstream>

#include <QImage>
#include <QCoreApplication>
#include <QCommandLineParser>

#include <Eigen/Core>

#include "laplacian.h"


/*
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

// Returns floats in the range (0, 1)
Eigen::VectorXf read_ppm(const std::string& ppm_file,
                        int& width, int& height)
{
    std::ifstream in(ppm_file);
    if (in) {
        std::string format;
        in >> format;

        if (format != "P3") {
            std::cerr << "Only read P3 for now.\n";
            return Eigen::VectorXf();
        }

        int max_val;
        in >> width >> height >> max_val;
        //in.get();
        std::cout << width << "; " << height << "; " << max_val << "\n";

        Eigen::VectorXf input(width * height * 3);
        for (int i=0; i<width*height*3; ++i) {
            int val;
            in >> val;
            input[i] = float(val) / float(max_val);
        }
        //in.read((char*)bytes.data(), width * height * 3);

        return input;
    }

    return Eigen::VectorXf();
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
    Eigen::VectorXf rgb = read_ppm(in_ppm, width, height);

    // Convert float (0, 1.0) to floats (-1.0, 1.0)
    Eigen::VectorXf normals = (rgb.array() - 0.5f).matrix() * 2.0f;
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
*/

QImage norm_image(const Eigen::VectorXf &hs, int width, int height)
{
    const double min = hs.minCoeff();
    const double max = hs.maxCoeff();
    std::cout << "min: " << min << " max: " << max << std::endl;
    QImage img(width, height, QImage::Format_RGB32);

    for (int i = 0; i < height; ++i) {
        for (int j = 0; j < width; ++j) {
            int idx = i * width + j;
            int color = (int)(255.0f *  (hs[idx] - min) / (max - min));
            img.setPixelColor(j, i, QColor(color, color, color));
        }
    }

    return img;
}

int main(int argc, char **argv)
{
    QCoreApplication app(argc, argv);
    QCoreApplication::setApplicationName("normal2height geometry method");
    QCoreApplication::setApplicationVersion("0.1");

    QCommandLineParser parser;
    parser.addHelpOption();
    parser.addVersionOption();

    parser.addPositionalArgument("source", QCoreApplication::translate("main", "Source normal file ."));
    parser.addPositionalArgument("destination", QCoreApplication::translate("main", "Destination file."));

    // Process the actual command line arguments given by the user
    parser.process(app);

    const QStringList args = parser.positionalArguments();
    if (args.size() != 2) {
        parser.showHelp(1);
    }
    QImage normal_img(args.at(0));
    // Flip the image vertically so that we can have the pixels going "up" in
    // the y-direction. Qt images are flipped such that they go from top to
    // bottom. This makes are math easier when dealing with x,y coordinates
    normal_img = normal_img.mirrored(false,true);

    const int width = normal_img.width();
    const int height = normal_img.height();

    Eigen::Matrix3Xf normals;
    normals.resize(3, width * height);
    for (int i = 0; i < height; ++i) {
        for (int j = 0; j < width; ++j) {
            Eigen::Vector3f n(normal_img.pixelColor(j, i).redF() * 2.0f - 1.0f,
                              normal_img.pixelColor(j, i).greenF() * 2.0f - 1.0f,
                              normal_img.pixelColor(j, i).blueF() * 2.0f - 1.0f);
            normals.col(j * normal_img.height() + i) = n.normalized();
        }
    }
    std::cout << "\n";

    Eigen::VectorXf heights = normalsToHeightField(normals, width, height);
    //Eigen::VectorXf heights = normalsToHeightFieldIterative4(normals, width, height);

    QImage height_img = norm_image(heights, width, height);
    // Flip the results back into what Qt expects.
    height_img = height_img.mirrored(false,true);
    height_img.save(args.at(1));
}
