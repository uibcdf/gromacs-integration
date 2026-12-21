#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>

#include "h5msm_writer.h"

int main(int argc, char** argv)
{
    if (argc != 2)
    {
        return 2;
    }
    try
    {
        const std::array<real, 9> box = { 3.0, 0, 0, 0.25, 4.0, 0, 0.125, 0.25, 5.0 };
        std::array<real, 9> positions  = { 0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0 };
        {
            gmx::H5msmWriter writer(argv[1], 3);
            writer.append(positions.data(), 3, box.data(), INT64_C(4294967298), 0.125);
            positions[0] = 1.25;
            writer.append(positions.data(), 3, box.data(), INT64_C(4294967301), 0.375);
            try
            {
                writer.append(positions.data(), 3, box.data(), INT64_C(4294967301), 0.5);
                return 3;
            }
            catch (const std::exception&)
            {
                writer.flush();
            }
        }
        try
        {
            gmx::H5msmWriter duplicate(argv[1], 3);
            return 4;
        }
        catch (const std::exception&)
        {
        }
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
