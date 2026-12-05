/////////////////////////////////////////////////////////////////////////
//                      hydrodynamics analysis
//                          photon emission
//
//              author: Chun Shen <shen@mps.ohio-state.edu>
//              copyright: Chun Shen
//
//  This program calculates the photon emission from the relativistic
//  heavy ion collision.
//
//  To do in the future:
/////////////////////////////////////////////////////////////////////////

#include <exception>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

#include "./Hydroinfo_MUSIC.h"
#include "./Hydroinfo_h5.h"
#include "./ParameterReader.h"
#include "./PhotonEmission.h"
#include "./Stopwatch.h"
#include "./gauss_quadrature.h"

using namespace std;

int main(int argc, char **argv) {
    Stopwatch sw;

    sw.tic();
    std::shared_ptr<ParameterReader> paraRdr(new ParameterReader());
    paraRdr->readFromFile("photonParameters.input");
    paraRdr->readFromArguments(argc, argv);

    const double hydro_flag = paraRdr->getVal("hydro_flag");
    if (hydro_flag != static_cast<int>(HydroReadMode::Hdf5)
        && hydro_flag != static_cast<int>(HydroReadMode::Music)) {
        std::cerr << "Unsupported hydro_flag=" << hydro_flag
                  << ". Use 0 for HDF5 or 2 for MUSIC output_evolution_data=2."
                  << std::endl;
        return 1;
    }
    const auto read_mode =
        static_cast<HydroReadMode>(static_cast<int>(hydro_flag));

    // create integration grid along eta direction for boost-invariant medium
    int neta = paraRdr->getVal("neta");
    double eta_i = paraRdr->getVal("eta_i");
    double eta_f = paraRdr->getVal("eta_f");
    std::vector<double> eta(neta), eta_weight(neta);
    gauss_quadrature(
        neta, 1, 0.0, 0.0, eta_i, eta_f, eta.data(), eta_weight.data());

    std::unique_ptr<PhotonEmission> emission;
    try {
        emission.reset(new PhotonEmission(paraRdr));
    } catch (const std::invalid_argument &error) {
        std::cerr << "Invalid emission parameters: " << error.what()
                  << std::endl;
        return 1;
    }
    PhotonEmission &thermalPhotons = *emission;

    if (read_mode == HydroReadMode::Hdf5) {
        const int buffer_size = paraRdr->getVal("HydroinfoBuffersize");
        const int viscosity_flag = paraRdr->getVal("HydroinfoVisflag");
        HydroinfoH5 hydro("results/JetData.h5", buffer_size, viscosity_flag);
        thermalPhotons.calPhotonemission(&hydro, eta.data(), eta_weight.data());
    } else {
        Hydroinfo_MUSIC hydro;
        try {
            hydro.readHydroData(read_mode);
            if (hydro.isBoostInvariant()) {
                thermalPhotons.calPhotonemission(
                    &hydro, eta.data(), eta_weight.data());
            } else {
                thermalPhotons.calPhotonemission_3d(&hydro);
            }
        } catch (const std::exception &error) {
            std::cerr << "MUSIC evolution error: " << error.what() << std::endl;
            return 1;
        }
    }

    // Combine channel moments and write the integrated spectra and harmonics.
    thermalPhotons.outputPhotonSpvn();

    sw.toc();
    cout << "totally takes : " << sw.takeTime() << " seconds." << endl;

    return 0;
}
