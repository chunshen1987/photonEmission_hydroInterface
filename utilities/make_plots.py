#!/usr/bin/env python3

from sys import argv
from os import path
import matplotlib.pyplot as plt
from numpy import *

ViscousList = ["eq", "vis", "bulkvis", "tot",
               "vis_deltaf_restricted", "bulkvis_deltaf_restricted"]

HGList = ["HG_2to2_meson_total", "HG_omega", "HG_pipi_bremsstrahlung",
          "HG_rho_spectralfun"]

QGPList = ["QGP_2to2_total", "QGP_AMYcollinear"]

try:
    RESULTS = path.abspath(argv[1])
except:
    print("Usage: {} RESULTFolder".format(argv[0]))
    exit(0)

visType = 3
print("Making plots from {} ...".format(RESULTS))


def read_channel(channel):
    return loadtxt(
        path.join(RESULTS, "{}_Spvn_{}.dat".format(channel, ViscousList[visType])),
        ndmin=2,
    )


def elliptic_flow(data):
    return data[:, 4] + 1j * data[:, 5]


npT = 0
# plot photon spectra
fig = plt.figure()
ax = plt.axes([0.12, 0.12, 0.83, 0.83])
for ichannel in QGPList + HGList:
    data = read_channel(ichannel)
    npT = len(data[:, 0])
    plt.plot(data[:, 0], data[:, 1], label=ichannel)
plt.legend(loc=0)
plt.yscale("log")
plt.xlabel(r"$p_T$ (GeV)")
plt.ylabel(r"$dN/(2\pi p_T dp_T dy)$ (GeV$^{-2}$)")
plt.savefig("photon_spectra_individual_channels.pdf")

pTArr = zeros(npT)
QGPtotal = zeros(npT)
HGtotal = zeros(npT)
Thermaltotal = zeros(npT)
for ichannel in QGPList:
    data = read_channel(ichannel)
    pTArr = data[:, 0]
    QGPtotal += data[:, 1]
for ichannel in HGList:
    data = read_channel(ichannel)
    HGtotal += data[:, 1]
Thermaltotal = QGPtotal + HGtotal
fig = plt.figure()
ax = plt.axes([0.12, 0.12, 0.83, 0.83])
plt.plot(pTArr, QGPtotal, label="QGP")
plt.plot(pTArr, HGtotal, label="HG")
plt.plot(pTArr, Thermaltotal, label="Thermal")
plt.legend(loc=0)
plt.yscale("log")
plt.xlabel(r"$p_T$ (GeV)")
plt.ylabel(r"$dN/(2\pi p_T dp_T dy)$ (GeV$^{-2}$)")
plt.savefig("photon_spectra_QGP_and_HG.pdf")

# plot photon v2
fig = plt.figure()
ax = plt.axes([0.12, 0.12, 0.83, 0.83])
for ichannel in QGPList + HGList:
    data = read_channel(ichannel)
    plt.plot(data[:, 0], absolute(elliptic_flow(data)), label=ichannel)
plt.legend(loc=0)
plt.xlabel(r"$p_T$ (GeV)")
plt.ylabel(r"$v_2$")
plt.savefig("photon_v2_individual_channels.pdf")

pTArr = zeros(npT)
QGPmoment = zeros(npT, dtype=complex)
HGmoment = zeros(npT, dtype=complex)
Thermalv2 = zeros(npT)
fig = plt.figure()
ax = plt.axes([0.12, 0.12, 0.83, 0.83])
for ichannel in QGPList:
    data = read_channel(ichannel)
    pTArr = data[:, 0]
    QGPmoment += data[:, 1] * elliptic_flow(data)
for ichannel in HGList:
    data = read_channel(ichannel)
    HGmoment += data[:, 1] * elliptic_flow(data)
QGPv2 = absolute(divide(
    QGPmoment, QGPtotal, out=zeros_like(QGPmoment), where=QGPtotal != 0
))
HGv2 = absolute(divide(
    HGmoment, HGtotal, out=zeros_like(HGmoment), where=HGtotal != 0
))
Thermalv2 = absolute(divide(
    QGPmoment + HGmoment, Thermaltotal, out=zeros_like(QGPmoment),
    where=Thermaltotal != 0
))
fig = plt.figure()
ax = plt.axes([0.12, 0.12, 0.83, 0.83])
plt.plot(pTArr, QGPv2, label="QGP")
plt.plot(pTArr, HGv2, label="HG")
plt.plot(pTArr, Thermalv2, label="Thermal")
plt.legend(loc=0)
plt.xlabel(r"$p_T$ (GeV)")
plt.ylabel(r"$v_2$")
plt.savefig("photon_v2_QGP_vs_HG.pdf")
