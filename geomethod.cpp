#include <QImage>
#include <QCoreApplication>
#include <QCommandLineParser>
#include <QDebug>
#include <QFileInfo>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include <iostream>

QImage norm_image(const Eigen::VectorXd &hs, int width, int height)
{
    const double min = hs.minCoeff();
    const double max = hs.maxCoeff();
    std::cout << "min: " << min << " max: " << max << std::endl;
    QImage img(width, height, QImage::Format_RGB32);

    for (int i = 0; i < height; ++i) {
        for (int j = 0; j < width; ++j) {
            int idx = i * width + j;
            int color = (int)(255.0 *  (hs[idx] - min) / (max - min));
            img.setPixelColor(j, i, QColor(color, color, color));
        }
    }

    return img;
}

std::pair<Eigen::SparseMatrix<double>, Eigen::VectorXd>
compute_D_deltas(const Eigen::Matrix3Xd &normals, int width, int height, const Eigen::VectorXd &mask_vec)
{
    auto colidx = [width, height](int i, int j) -> int {
        if (i >= height) i = 0;
        if (i < 0) i = height - 1;
        if (j >= width) j = 0;
        if (j < 0) j = width - 1;
        int idx = i * width + j;
        return idx;
    };

    std::vector<Eigen::Triplet<double>> D_triplets;
    D_triplets.reserve(8 * width * height);
    Eigen::VectorXd deltas(4 * width * height);

    //  Setup our delta equations
    int row = 0;
    for (int i = 0; i < height; ++i) {
        for (int j = 0; j < width; ++j) {
            Eigen::Vector3d n = normals.col(colidx(i ,j));

            // left
            D_triplets.emplace_back(row, colidx(i, j - 1), -1.0);
            D_triplets.emplace_back(row, colidx(i, j), 1.0);
            deltas[row] = n.dot(Eigen::Vector3d(-1, 0, 0)) * mask_vec[colidx(i, j - 1)];
            ++row;

            // right
            D_triplets.emplace_back(row, colidx(i, j + 1), -1.0);
            D_triplets.emplace_back(row, colidx(i, j), 1.0);
            deltas[row] = n.dot(Eigen::Vector3d(1, 0, 0)) * mask_vec[colidx(i, j + 1)];
            ++row;

            // top
            D_triplets.emplace_back(row, colidx(i + 1, j), -1.0);
            D_triplets.emplace_back(row, colidx(i, j), 1.0);
            deltas[row] = n.dot(Eigen::Vector3d(0, 1, 0)) * mask_vec[colidx(i + 1, j)];
            ++row;

            // bottom
            D_triplets.emplace_back(row, colidx(i - 1, j), -1.0);
            D_triplets.emplace_back(row, colidx(i, j), 1.0);
            deltas[row] = n.dot(Eigen::Vector3d(0, -1, 0)) * mask_vec[colidx(i  - 1, j)];
            ++row;
        }
    }
    Eigen::SparseMatrix<double> D(4*width * height, width * height);
    D.setFromTriplets(D_triplets.begin(), D_triplets.end());

    return std::make_pair(D, deltas);
}

Eigen::VectorXd integrate_normals_iterative(const Eigen::Matrix3Xd &normals,
                                            const Eigen::VectorXd &mask,
                                            int width, int height, int iterations)
{
    Eigen::VectorXd h = Eigen::VectorXd::Zero(width * height);
    Eigen::VectorXd hold = Eigen::VectorXd::Zero(width * height);

    auto colidx = [width, height](int i, int j) -> int {
        if (i >= height) i = 0;
        if (i < 0) i = height - 1;
        if (j >= width) j = 0;
        if (j < 0) j = width - 1;
        int idx = i * width + j;
        return idx;
    };

    // precompute \div n
    Eigen::VectorXd div_n = Eigen::VectorXd::Zero(width * height);
    auto D_deltas = compute_D_deltas(normals, width, height, mask);
    div_n = D_deltas.first.transpose() * D_deltas.second;

    for (int iter = 0; iter <= iterations; ++iter) {
        for (int i = 0; i < height; ++i) {
            for (int j = 0; j < width; ++j) {
                h[colidx(i, j)] = 0.25 * (div_n[colidx(i, j)] + hold[colidx(i + 1, j)] + hold[colidx(i - 1, j)] + hold[colidx(i, j + 1)] + hold[colidx(i, j - 1)]);
            }
        }
        hold = h;
        // if (iter % 1000 == 0) {
        //     QImage img = norm_image(h, width, height);
        //     img.save(QString("iteration_%1.jpg").arg(iter));
        // }
    }
    return h;
}

Eigen::VectorXd integrate_normals_lsq(const Eigen::Matrix3Xd &normals,
                                      const Eigen::VectorXd &mask,
                                      int width, int height)
{
    Eigen::VectorXd h = Eigen::VectorXd::Zero(width * height);

    auto [D, deltas] = compute_D_deltas(normals, width, height, mask);
    Eigen::SparseMatrix<double> A = D.transpose() * D;

    std::cout << "Factor\n";
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver(A);
    if (solver.info() != Eigen::Success) {
        std::cerr << "Unable to factor matrix!\n";
        return Eigen::VectorXd::Zero(width * height);
    }

    std::cout << "Solve\n";
    return solver.solve(D.transpose() * deltas);
}

Eigen::VectorXd integrate_normals(const Eigen::Matrix3Xd &normals, int width, int height)
{
    Eigen::VectorXd heights_x = Eigen::VectorXd::Zero(normals.cols());
    Eigen::VectorXd heights_y = Eigen::VectorXd::Zero(normals.cols());

    for (int i = 0; i < height; ++i) {
        for (int j = 0; j < width; ++j) {
            int idx = i * width + j;

            double hx = 0.0;
            double hy = 0.0;

            if ((j - 1) >= 0) {
                hx += heights_x[i*width + (j - 1)] + normals.col(idx).dot(Eigen::Vector3d(-1, 0, 0));
            }
            if ((i - 1) >= 0) {
                hy += heights_y[(i-1)*width + j] + normals.col(idx).dot(Eigen::Vector3d(0, 1, 0));
            }
            heights_x[idx] = std::max(std::min(hx, 300.0), -300.0);
            heights_y[idx] = std::max(std::min(hy, 300.0), -300.0);
        }
    }

    return (heights_x + heights_y);
}

Eigen::VectorXd create_mask_from_image(const QString &filepath, int width, int height)
{
    Eigen::VectorXd mask = Eigen::VectorXd::Ones(width * height);
    if (!QFileInfo(filepath).exists()) {
        return mask;
    }
    QImage image(filepath);
    image = image.mirrored(false,true); // flip to make things consistent
    if (image.width() != width || image.height() != height) {
        qWarning() << "Mask image does not match input image dimensions";
        return mask;
    }

    for (int i = 0; i < height; ++i) {
        for (int j = 0; j < width; ++j) {
            mask[i * width + j] = image.pixelColor(j, i).redF();
        }
    }
    return mask;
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

    parser.addOption(QCommandLineOption({"m", "method"}, "Method to use for solving normal -> height", "method", "lsq"));
    parser.addOption(QCommandLineOption("iter", "Iterations to when method is set to iterative", "iterations", "1000"));
    parser.addOption(QCommandLineOption("mask", "mask image to use for weighted solves", "mask", ""));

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

    Eigen::Matrix3Xd normals;
    normals.resize(3, width * height);
    for (int i = 0; i < height; ++i) {
        for (int j = 0; j < width; ++j) {
            Eigen::Vector3d n(normal_img.pixelColor(j, i).redF() * 2 - 1.0,
                              normal_img.pixelColor(j, i).greenF() * 2 - 1.0,
                              normal_img.pixelColor(j, i).blueF() * 2 - 1.0);
            normals.col(i * normal_img.width() + j) = n.normalized();
        }
    }

    QString mask_image_path = parser.value("mask");
    Eigen::VectorXd mask = create_mask_from_image(mask_image_path, width, height);

    QString method = parser.value("method");
    Eigen::VectorXd heights;
    if (method == "lsq") {
        heights = integrate_normals_lsq(normals, mask, width, height);
    } else if (method == "iterative") {
        int iterations = parser.value("iter").toInt();
        heights = integrate_normals_iterative(normals, mask, width, height, iterations);
    } else {
        qCritical() << "Invalid method: " << method << ". Use either lsq or iterative";
        parser.showHelp(1);
    }

    QImage height_img = norm_image(heights, width, height);
    // Flip the results back into what Qt expects.
    height_img = height_img.mirrored(false,true);
    height_img.save(args.at(1));
}
