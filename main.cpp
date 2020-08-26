
#include <array>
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
            int idx = j * height + i;
            int color = (int)(255.0f *  (hs[idx] - min) / (max - min));
            img.setPixelColor(j, i, QColor(color, color, color));
        }
    }

    return img;
}

QImage height2image(const Eigen::VectorXf &hs, int width, int height)
{
    QImage img(width, height, QImage::Format_RGB32);

    for (int i = 0; i < height; ++i) {
        for (int j = 0; j < width; ++j) {
            int idx = j * height + i;
            //int color = (int)(255.0f * hs[idx]);
            QColor c;
            c.setRedF(hs[idx]);
            c.setGreenF(hs[idx]);
            c.setBlueF(hs[idx]);
            img.setPixelColor(j, i, c);
            //img.setPixelColor(j, i, QColor(color, color, color));
        }
    }

    return img;
}

Eigen::VectorXf image2height(const QImage& img)
{
    Eigen::VectorXf out(img.width() * img.height());

    for (int i = 0; i < img.height(); ++i) {
        for (int j = 0; j < img.width(); ++j) {
            int idx = j * img.height() + i;
            out[idx] = img.pixelColor(j,i).redF() / 255.0f;
        }
    }

    return out;
}

Eigen::Matrix3Xf image2normals(const QImage& img)
{
    Eigen::Matrix3Xf normals(3, img.width() * img.height());

    for (int i = 0; i < img.height(); ++i) {
        for (int j = 0; j < img.width(); ++j) {
            Eigen::Vector3f n(img.pixelColor(j, i).redF() * 2.0f - 1.0f,
                              img.pixelColor(j, i).greenF() * 2.0f - 1.0f,
                              img.pixelColor(j, i).blueF() * 2.0f - 1.0f);
            normals.col(j * img.height() + i) = n.normalized();
        }
    }

    return normals;
}

Eigen::Matrix2Xf image2mask(const QImage& img)
{
    Eigen::Matrix2Xf mask(2, img.width() * img.height());

    for (int i = 0; i < img.height(); ++i) {
        for (int j = 0; j < img.width(); ++j) {
            double c = img.pixelColor(j,i).redF();
            mask.col(j * img.height() + i) << c, c;
        }
    }

    return mask;
}

Eigen::VectorXf upsample(const Eigen::VectorXf& in, int in_w, int in_h)
{
    Eigen::VectorXf out(2 * in_w * 2 * in_h);

    for (int i=0; i<in_w; ++i) {
        for (int j=0; j<in_h; ++j) {
            float curr_h = in(j * in_h + i);
            for (int x=0; x<2; ++x) {
                for (int y=0; y<2; ++y) {
                    out((2 * j + y) * 2 * in_h + 2 * i + x) = curr_h;
                }
            }
        }
    }

    return out;
}

Eigen::Matrix2Xf normal2mask(const Eigen::Matrix3Xf& normals, int width, int height)
{
    auto idx = [&](int x, int y) {
        int ex  = x < 0 ? width - 1 : (x > width - 1 ? width - 1 : x);
        int why = y < 0 ? height - 1 : (y > height - 1 ? height - 1 : y);
        return height * ex + why;
    };

    auto map_func = [](double x) {
        return 1.0 - x * x * x;
    };

    Eigen::Matrix2Xf mask(2, normals.cols());

    for (int x=0; x<width; ++x) {
        for (int y=0; y<height; ++y) {
            int i  = idx(x, y);
            int ix = idx(x+1, y);
            int iy = idx(x, y+1);

            mask.col(i) << map_func(std::fabs(normals(0,i) - normals(1,ix)) * 0.5),
                           map_func(std::fabs(normals(1,i) - normals(1,iy)) * 0.5);

            //const double dp_x = normals.col(i).dot(normals.col(ix));
            //const double dp_y = normals.col(i).dot(normals.col(iy));
            //mask.col(i) << map_func(dp_x), map_func(dp_y);
        }
    }

    return mask;
}

template <typename Func>
Eigen::VectorXf pyramidNormalToHeight(const QImage& normals, Func n2h)
{
    const std::array<int, 11> size_levels
    { 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096 };

    const int n_levels = std::count_if(size_levels.begin(), size_levels.end(),
            [&](int h) { return h < normals.width(); });

    std::cout << "n_levels: " << n_levels << "\n";
    std::cout << "In dims: " << normals.width() << " x " << normals.height() << "\n";

    // Generate all the normal maps at the differen size levels
    std::vector<Eigen::Matrix3Xf> normal_maps;
    std::vector<int> sizes;
    for (int i=0; i<n_levels; ++i) {
        sizes.push_back(size_levels[i]);
        normal_maps.emplace_back(image2normals(normals.scaled(size_levels[i], size_levels[i])));
    }
    sizes.push_back(normals.width()); // NOTE: Assumes square image
    normal_maps.push_back(image2normals(normals));
    
    std::vector<Eigen::Matrix2Xf> masks;
    for (size_t i=0; i<normal_maps.size(); ++i) {
        masks.emplace_back(normal2mask(normal_maps[i], sizes[i], sizes[i]));
    }

    // Generate blank heightmaps at the required sizes
    std::vector<Eigen::VectorXf> heights;
    for (const auto& nmap : normal_maps) {
        heights.push_back(Eigen::VectorXf::Zero(nmap.cols()));
    }

    // First directly solve the first level
    heights.front() = n2h(normal_maps.front(), masks.front(), sizes.front(), sizes.front(), heights.front());

    // Go through each level, solve for height
    for (size_t i=1; i<normal_maps.size(); ++i) {
        // Initialze heightmap with an upsampled version of the previous layer height
        //QImage img = height2image(heights[i-1], sizes[i-1], sizes[i-1]).scaled(sizes[i], sizes[i]);
        //Eigen::VectorXf h0 = image2height(img);
        Eigen::VectorXf h0 = upsample(heights[i-1], sizes[i-1], sizes[i-1]);
        std::cout << "Solving for height " << i << ": " << sizes[i] << "\n";
        heights[i] = n2h(normal_maps[i], masks[i], sizes[i], sizes[i], h0);
        std::cout << "done\n";
    }

    return heights.back();
}

// Same as above but uses an input image for the mask
template <typename Func>
Eigen::VectorXf pyramidNormalToHeight(const QImage& normals, const QImage& mask, Func n2h)
{
    const std::array<int, 11> size_levels
    { 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096 };

    const int n_levels = std::count_if(size_levels.begin(), size_levels.end(),
            [&](int h) { return h < normals.width(); });

    std::cout << "n_levels: " << n_levels << "\n";
    std::cout << "In dims: " << normals.width() << " x " << normals.height() << "\n";

    // Generate all the normal maps at the differen size levels
    std::vector<Eigen::Matrix3Xf> normal_maps;
    std::vector<int> sizes;
    for (int i=0; i<n_levels; ++i) {
        sizes.push_back(size_levels[i]);
        normal_maps.emplace_back(image2normals(normals.scaled(size_levels[i], size_levels[i])));
    }
    sizes.push_back(normals.width()); // NOTE: Assumes square image
    normal_maps.push_back(image2normals(normals));
    
    std::vector<Eigen::Matrix2Xf> masks;
    std::transform(sizes.begin(), sizes.end(), std::back_inserter(masks),
            [&](int s) { return image2mask(mask.scaled(s, s)); });

    // Generate blank heightmaps at the required sizes
    std::vector<Eigen::VectorXf> heights;
    for (const auto& nmap : normal_maps) {
        heights.push_back(Eigen::VectorXf::Zero(nmap.cols()));
    }

    // First directly solve the first level
    heights.front() = n2h(normal_maps.front(), masks.front(), sizes.front(), sizes.front(), heights.front());

    // Go through each level, solve for height
    for (size_t i=1; i<normal_maps.size(); ++i) {
        // Initialze heightmap with an upsampled version of the previous layer height
        //QImage img = height2image(heights[i-1], sizes[i-1], sizes[i-1]).scaled(sizes[i], sizes[i]);
        //Eigen::VectorXf h0 = image2height(img);
        Eigen::VectorXf h0 = upsample(heights[i-1], sizes[i-1], sizes[i-1]);
        std::cout << "Solving for height " << i << ": " << sizes[i] << "\n";
        heights[i] = n2h(normal_maps[i], masks[i], sizes[i], sizes[i], h0);
        std::cout << "done\n";
    }

    return heights.back();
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
    if (args.size() < 2) {
        parser.showHelp(1);
    }
    QImage normal_img(args.at(0));
    // Flip the image vertically so that we can have the pixels going "up" in
    // the y-direction. Qt images are flipped such that they go from top to
    // bottom. This makes are math easier when dealing with x,y coordinates
    normal_img = normal_img.mirrored(false,true);

    const int width = normal_img.width();
    const int height = normal_img.height();

    //Eigen::Matrix2Xf mask = normal2mask(image2normals(normal_img), width, height);
    //Eigen::VectorXf mask_out = mask.colwise().norm();
    //QImage mask_img = norm_image(mask_out, width, height);
    //mask_img = mask_img.mirrored(false, true);
    //mask_img.save("mask.png");
    
    Eigen::VectorXf heights;
    if (args.size() > 2) {
        QImage mask_img(args.at(1));
        heights = pyramidNormalToHeight(normal_img, mask_img, normalsToHeightFieldIterativeER);
    } else {
        heights = pyramidNormalToHeight(normal_img, normalsToHeightFieldIterativeER);
    }

    //Eigen::Matrix3Xf normals = image2normals(normal_img);
    //Eigen::VectorXf heights = normalsToHeightFieldIterativeER(normals, width, height,
    //        normalsToHeightField(normals, width, height));

    //Eigen::VectorXf heights = normalsToHeightField(normals, width, height);
    //Eigen::VectorXf heights = normalsToHeightFieldIterativeWarmUp(normals, width, height);

    QImage height_img = norm_image(heights, width, height);
    // Flip the results back into what Qt expects.
    height_img = height_img.mirrored(false,true);
    height_img.save(args.at(args.size() - 1));
}

