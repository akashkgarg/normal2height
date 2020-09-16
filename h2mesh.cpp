#include <QImage>
#include <QCoreApplication>
#include <QCommandLineParser>
#include <QDebug>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include <iostream>
#include <fstream>

void write_mesh(const Eigen::VectorXd &heights, int w, int h, QString outfile)
{
    Eigen::Matrix4Xi indices = Eigen::Matrix4Xi::Zero(4, (w-1)*(h-1));
    for (int i = 0; i < h - 1; ++i) {
        for (int j = 0; j < w - 1; ++j) {
            indices.col(i * (w-1) + j) = Eigen::Vector4i(i*w + j,
                                                         i*w + j + 1,
                                                         (i+1)*w +j + 1,
                                                         (i+1)*w + j);
        }
    }

    std::ofstream file;
    file.open (outfile.toStdString().c_str(), std::ofstream::out);
    if (!file.good()) {
        throw std::invalid_argument("Could not open obj file for writing: " + outfile.toStdString());
    }

    for (int i = 0; i < h; ++i) {
        for (int j = 0; j < w; ++j) {
            file << "v " << j << " " << i << " " << heights[i*w + j] << std::endl;
        }
    }

    for (int i = 0; i < indices.cols(); ++i) {
        file << "f " << (indices.col(i) + Eigen::Vector4i::Ones()).transpose() << std::endl;
    }

    file.close();
}

int main(int argc, char **argv)
{
    QCoreApplication app(argc, argv);
    QCoreApplication::setApplicationName("convert height -> mesh");
    QCoreApplication::setApplicationVersion("0.1");

    QCommandLineParser parser;
    parser.addHelpOption();
    parser.addVersionOption();

    parser.addPositionalArgument("source", QCoreApplication::translate("main", "Source height file ."));
    parser.addPositionalArgument("destination", QCoreApplication::translate("main", "Destination file."));
    parser.addOption(QCommandLineOption({"s", "scale"}, "how much to weight the height", "scale", "64"));

    // Process the actual command line arguments given by the user
    parser.process(app);

    const QStringList args = parser.positionalArguments();
    if (args.size() != 2) {
        parser.showHelp(1);
    }
    QImage height_img(args.at(0));
    // Flip the image vertically so that we can have the pixels going "up" in
    // the y-direction. Qt images are flipped such that they go from top to
    // bottom. This makes are math easier when dealing with x,y coordinates
    height_img = height_img.mirrored(false,true);

    const int width = height_img.width();
    const int height = height_img.height();

    Eigen::VectorXd heights;
    heights.resize(width * height);
    for (int i = 0; i < height; ++i) {
        for (int j = 0; j < width; ++j) {
            heights[i * width + j] = height_img.pixelColor(j, i).redF();
        }
    }

    double scale = parser.value("scale").toDouble();
    heights *= scale;

    write_mesh(heights, width, height, args.at(1));
}
