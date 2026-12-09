#pragma once

#include <memory>

#include "experiment/base_set.h"
#include "experiment/polarization_set/polarization_set.h"
#include "single/source/source.h"

using complex128 = std::complex<double>;


class BaseSourceSet : public BaseSet {  // Abstract Class for Sources
public:
    std::vector<double> wavelength;

    PolarizationSet polarization;
    std::vector<double> numerical_aperture;
    std::vector<double> optical_power;
    std::vector<double> amplitude;

    BaseSourceSet() = default;

    virtual ~BaseSourceSet() = default;

    virtual std::shared_ptr<BaseSource> get_source_by_index(const size_t) const = 0;

    virtual std::shared_ptr<BaseSource> get_source_by_index_sequential(const size_t) const = 0;
};


class GaussianPlaneWaveSourceSet : public BaseSourceSet
{
public:
    std::vector<std::string> attributes = {
        "wavelength",
        "polarization",
        "numerical_aperture",
        "optical_power"
    };
    GaussianPlaneWaveSourceSet() = default;

    GaussianPlaneWaveSourceSet(
        const std::vector<double>& wavelength,
        const PolarizationSet& polarization,
        const std::vector<double>& numerical_aperture,
        const std::vector<double>& optical_power,
        const bool is_sequential)
    {
        this->wavelength = wavelength;
        this->polarization = polarization;
        this->numerical_aperture = numerical_aperture;
        this->optical_power = optical_power;
        this->is_sequential = is_sequential;

        this->shape = {wavelength.size(), polarization.number_of_states(), numerical_aperture.size(), optical_power.size()};
        this->total_combinations = is_sequential ? shape[0] : get_vector_sigma(shape);
    }


    std::shared_ptr<BaseSource> get_source_by_index(const size_t flat_index) const override;

    std::shared_ptr<BaseSource> get_source_by_index_sequential(const size_t index) const override;

};


class FocusedGaussianSourceSet : public BaseSourceSet
{
public:
    std::vector<double> waist;
    std::vector<std::string> attributes = {
        "wavelength",
        "polarization",
        "waist",
        "optical_power"
    };
    FocusedGaussianSourceSet() = default;

    FocusedGaussianSourceSet(
        const std::vector<double>& wavelength,
        const PolarizationSet& polarization,
        const std::vector<double>& waist,
        const std::vector<double>& optical_power,
        const bool is_sequential)
    {
        this->wavelength = wavelength;
        this->polarization = polarization;
        this->waist = waist;
        this->optical_power = optical_power;
        this->is_sequential = is_sequential;

        this->shape = {wavelength.size(), polarization.number_of_states(), waist.size(), optical_power.size()};
        this->total_combinations = is_sequential ? shape[0] : get_vector_sigma(shape);
    }


    std::shared_ptr<BaseSource> get_source_by_index(const size_t flat_index) const override;

    std::shared_ptr<BaseSource> get_source_by_index_sequential(const size_t index) const override;

};


class PlaneWaveSourceSet : public BaseSourceSet
{
public:
    std::vector<std::string> attributes = {
        "wavelength",
        "polarization",
        "amplitude"
    };
    PlaneWaveSourceSet() = default;

    PlaneWaveSourceSet(const std::vector<double>& wavelength,
        const PolarizationSet& polarization,
        const std::vector<double>& amplitude,
        const bool is_sequential)
    {
        this->wavelength = wavelength;
        this->polarization = polarization;
        this->amplitude = amplitude;
        this->is_sequential = is_sequential;

        this->shape = {wavelength.size(), polarization.number_of_states(), amplitude.size()};
        this->total_combinations = is_sequential ? shape[0] : get_vector_sigma(shape);
    }

    std::shared_ptr<BaseSource> get_source_by_index(const size_t flat_index) const override;

    std::shared_ptr<BaseSource> get_source_by_index_sequential(const size_t index) const override;

};
