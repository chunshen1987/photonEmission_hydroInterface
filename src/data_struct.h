#ifndef DATA_STRUCT_H_
#define DATA_STRUCT_H_

namespace PhysConsts {
const double hbarC = 0.19733;
const double alphaEM = 1. / 137.035999;
const double MElectron = 0.5109989461e-3;  // electron mass / GeV
const double MMuon = 0.1056583755;         // muon mass / GeV
}  // namespace PhysConsts

enum class HydroReadMode {
    Hdf5 = 0,
    Music = 2,  // MUSIC output_evolution_data = 2
};

struct fluidCell {
    float ed, sd, temperature, pressure;
    float vx, vy, vz;
    float pi[4][4];
    float bulkPi;
    float muB;
    float bulkEnthalpy, cs2;  // MUSIC transport inputs
};

class fluidCell_3D_new {
  public:
    int itau = 0;
    int ix = 0;
    int iy = 0;
    int ieta = 0;
    float temperature = 0.;
    float ux = 0;
    float uy = 0;
    float uz = 0;
    float cs2 = 0;
    float enthalpy = 0.;  // GeV/fm^3
    float muB = 0;
    // the shear stress tensor are already divided by e+P
    float pi11 = 0;
    float pi12 = 0;
    float pi13 = 0;
    float pi22 = 0;
    float pi23 = 0;
    float bulkPi = 0;

    fluidCell_3D_new operator+(fluidCell_3D_new const &obj) {
        fluidCell_3D_new res;
        res.temperature = temperature + obj.temperature;
        res.ux = ux + obj.ux;
        res.uy = uy + obj.uy;
        res.uz = uz + obj.uz;
        res.cs2 = cs2 + obj.cs2;
        res.enthalpy = enthalpy + obj.enthalpy;
        res.muB = muB + obj.muB;
        res.pi11 = pi11 + obj.pi11;
        res.pi12 = pi12 + obj.pi12;
        res.pi13 = pi13 + obj.pi13;
        res.pi22 = pi22 + obj.pi22;
        res.pi23 = pi23 + obj.pi23;
        res.bulkPi = bulkPi + obj.bulkPi;
        return (res);
    }

    fluidCell_3D_new operator*(const double a) {
        fluidCell_3D_new res;
        res.temperature = temperature * a;
        res.ux = ux * a;
        res.uy = uy * a;
        res.uz = uz * a;
        res.cs2 = cs2 * a;
        res.enthalpy = enthalpy * a;
        res.muB = muB * a;
        res.pi11 = pi11 * a;
        res.pi12 = pi12 * a;
        res.pi13 = pi13 * a;
        res.pi22 = pi22 * a;
        res.pi23 = pi23 * a;
        res.bulkPi = bulkPi * a;
        return (res);
    }
};

#endif  // DATA_STRUCT_H_
