#include <QImage>
#include <QCoreApplication>
#include <QCommandLineParser>
#include <QDebug>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include <iostream>

QImage norm_image(const Eigen::Matrix3Xd &normals, int width, int height)
{
    QImage img(width, height, QImage::Format_RGB32);
    for (int i = 0; i < height; ++i) {
        for (int j = 0; j < width; ++j) {
            int idx = i * width + j;
            Eigen::Vector3d col = (255.0 *  (normals.col(idx) + Eigen::Vector3d::Constant(1.0)) * 0.5);
            img.setPixelColor(j, i, QColor(std::max(std::min((int)col[0], 255), 0),
                                           std::max(std::min((int)col[1], 255), 0),
                                           std::max(std::min((int)col[2], 255), 0)));
        }
    }

    return img;
}

Eigen::Matrix3Xd
compute_gradient(const Eigen::VectorXd &heights, int width, int height, double strength)
{
    auto colidx = [width, height](int i, int j) -> int {
        if (i >= height) i = 0;
        if (i < 0) i = height - 1;
        if (j >= width) j = 0;
        if (j < 0) j = width - 1;
        int idx = i * width + j;
        return idx;
    };

    Eigen::Matrix3Xd normals;
    normals.resize(3, width * height);

    // sobel to compute gradient
    for (int i = 0; i < height; ++i) {
        for (int j = 0; j < width; ++j) {
            double tl = heights[colidx(i + 1, j - 1)];
            double t = heights[colidx(i + 1, j)];
            double tr = heights[colidx(i + 1, j + 1)];
            double bl = heights[colidx(i - 1, j + 1)];
            double b = heights[colidx(i - 1, j)];
            double br = heights[colidx(i - 1, j + 1)];
            double l = heights[colidx(i, j - 1)];
            double r = heights[colidx(i, j + 1)];

            double dx = tr + 2*r + br -tl - 2*l - bl;
            double dy = bl + 2*b + br -tl - 2*t - tr;
            double dz = strength;

            Eigen::Vector3d n = Eigen::Vector3d(dx, dy, dz);

            n.normalize();
            normals.col(colidx(i, j)) = n;
        }
    }
    return normals;
}

int main(int argc, char **argv)
{
    QCoreApplication app(argc, argv);
    QCoreApplication::setApplicationName("convert height -> normal");
    QCoreApplication::setApplicationVersion("0.1");

    QCommandLineParser parser;
    parser.addHelpOption();
    parser.addVersionOption();

    parser.addPositionalArgument("source", QCoreApplication::translate("main", "Source height file ."));
    parser.addPositionalArgument("destination", QCoreApplication::translate("main", "Destination file."));
    parser.addOption(QCommandLineOption({"s", "strength"}, "how much to weight the z-dir normal", "strength", "1"));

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

    double strength = 1.0 / (double)parser.value("strength").toInt();
    Eigen::Matrix3Xd normals = compute_gradient(heights, width, height, strength);

    QImage normal_img = norm_image(normals, width, height);
    // Flip the results back into what Qt expects.
    normal_img = normal_img.mirrored(false,true);
    normal_img.save(args.at(1));
}
