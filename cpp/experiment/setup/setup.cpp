#include "setup.h"
#include <algorithm>
#include <exception>
#include <single/scatterer/mueller.h>
#include <sstream>
#ifdef _OPENMP
extern "C" int omp_get_max_threads();
#endif

void Setup::for_each_configuration(size_t count, const std::function<void(size_t)> &evaluate) {
    std::exception_ptr error;
    size_t failed_index = count;
#pragma omp parallel for
    for (long long index = 0; index < static_cast<long long>(count); ++index) {
        try {
            evaluate(static_cast<size_t>(index));
        } catch (...) {
// Rethrow the lowest failing row on the calling thread, independent of scheduling.
#pragma omp critical(pymiesim_sweep_error)
            {
                if (static_cast<size_t>(index) < failed_index) {
                    failed_index = static_cast<size_t>(index);
                    error = std::current_exception();
                }
            }
        }
    }
    if (error)
        std::rethrow_exception(error);
}

void Setup::pre_get() {
    if (!source_set || !scatterer_set)
        throw std::invalid_argument("A source set and a scatterer set are required.");
    if (source_set->is_sequential && scatterer_set->is_sequential && (!detector_set || detector_set->is_sequential)) {
        total_iterations = source_set->total_combinations;
        array_shape = {total_iterations};
    } else {
        array_shape = concatenate_vector(source_set->shape, scatterer_set->shape);
        total_iterations = source_set->total_combinations * scatterer_set->total_combinations;
        if (detector_set) {
            array_shape.insert(array_shape.end(), detector_set->shape.begin(), detector_set->shape.end());
            total_iterations *= detector_set->total_combinations;
        }
    }
}

void Setup::prepare_sweep(bool sequential) {
    pre_get();
    if (dynamic_cast<FocusedGaussianSourceSet *>(source_set.get()) && !dynamic_cast<SphereSet *>(scatterer_set.get()) && !dynamic_cast<CoreShellSet *>(scatterer_set.get()))
        throw std::invalid_argument("GaussianSet requires a homogeneous SphereSet or CoreShellSet.");

    if (source_set->is_sequential != sequential || scatterer_set->is_sequential != sequential || (detector_set && detector_set->is_sequential != sequential))
        throw std::invalid_argument(sequential ? "get_sequential requires sequential sets throughout." : "Cartesian execution requires Cartesian sets throughout.");
    if (sequential) {
        const auto check_lengths = [this](const BaseSet &component) {
            for (const size_t length : component.shape)
                if (length != total_iterations)
                    throw std::invalid_argument("Paired parameter sets must have equal lengths. Expected " + std::to_string(total_iterations) + ", got " + std::to_string(length) + ".");
        };
        check_lengths(*source_set);
        check_lengths(*scatterer_set);
        if (detector_set)
            check_lengths(*detector_set);
    }
    if (debug_mode)
        debug_print_state();
}

void Setup::debug_printf(const char *format, ...) const {
    if (!debug_mode)
        return;
    va_list args;
    va_start(args, format);
    vprintf(format, args);
    va_end(args);
}

// Example: You can also add a class-wide debug_print method.
void Setup::debug_print_state() const {
    if (!debug_mode)
        return;
    debug_printf("----- Setup Debug Info -----\n");
    debug_printf("SourceSet total combinations: %zu\n", source_set->total_combinations);
    debug_printf("ScattererSet total combinations: %zu\n", scatterer_set->total_combinations);
    if (detector_set)
        debug_printf("DetectorSet total combinations: %zu\n", detector_set->total_combinations);
    debug_printf("SourceSet shape: ");
    for (size_t dim : source_set->shape)
        debug_printf("%zu ", dim);
    debug_printf("\n");
    debug_printf("ScattererSet shape: ");
    for (size_t dim : scatterer_set->shape)
        debug_printf("%zu ", dim);
    debug_printf("\n");
    if (detector_set) {
        debug_printf("DetectorSet shape: ");
        for (size_t dim : detector_set->shape)
            debug_printf("%zu ", dim);
        debug_printf("\n");
    } else {
        debug_printf("DetectorSet: nullptr\n");
    }
    debug_printf("---------------------------------\n");
    debug_printf("\n---------------------------------\n");
}

std::tuple<std::vector<double>, std::vector<size_t>> Setup::get_measures(const std::vector<Getter> &getters) {
    prepare_sweep(false);

    if (getters.empty())
        throw std::invalid_argument("At least one measure is required.");

    const bool focused = dynamic_cast<FocusedGaussianSourceSet *>(source_set.get()) != nullptr;

    for (const auto getter : getters) {
        if (!getter && !detector_set)
            throw std::runtime_error("A detector_set is required for coupling computations.");

        if (getter && focused)
            throw std::invalid_argument("Use far fields or coupling with GaussianSet.");
    }

    auto shape = array_shape;

    if (getters.size() > 1)
        shape.insert(shape.begin(), getters.size());

    size_t size = 1;

    for (const auto extent : shape) {
        if (extent && size > std::vector<double>().max_size() / extent)
            throw std::length_error("Requested experiment array is too large.");

        size *= extent;
    }

    std::vector<double> output(size);
    const size_t detector_count = detector_set ? detector_set->total_combinations : 1;
    const size_t pair_count = detector_count ? total_iterations / detector_count : 0;

    // Split detector-heavy sweeps into independent ranges, each with its own
    // scatterer. Keep trailing optical combinations together for reuse.
    size_t workers = 1;
#ifdef _OPENMP
    workers = static_cast<size_t>(omp_get_max_threads());
#endif
    const bool coupling = std::find(getters.begin(), getters.end(), nullptr) != getters.end();
    const auto *diodes = dynamic_cast<const PhotodiodeSet *>(detector_set.get());
    const size_t optical_group = diodes ? std::max<size_t>(1, diodes->optical_combinations) : 1;
    const size_t groups = detector_count / optical_group;
    const size_t splits = coupling && pair_count && pair_count < workers ? std::min(groups, (workers + pair_count - 1) / pair_count) : 1;
    for_each_configuration(pair_count * splits, [&](size_t task) {
        const size_t pair = task / splits;
        const size_t split = task % splits;
        const size_t first_detector = (groups * split / splits) * optical_group;
        const size_t end_detector = (groups * (split + 1) / splits) * optical_group;
        auto source = source_set->get_source_by_index(pair / scatterer_set->total_combinations);
        auto scatterer = scatterer_set->get_scatterer_by_index(pair % scatterer_set->total_combinations);
        scatterer->init(source);
        if (debug_mode)
            scatterer->print_properties(3);
        for (size_t measure = 0; measure < getters.size(); ++measure) {
            const size_t offset = measure * total_iterations + pair * detector_count;
            if (const auto getter = getters[measure]) {
                std::fill(output.begin() + offset + first_detector, output.begin() + offset + end_detector, std::invoke(getter, *scatterer));
            } else if (diodes && optical_group > 1) {
                for (size_t start = first_detector; start < end_detector; start += optical_group) {
                    auto detector = std::static_pointer_cast<Photodiode>(diodes->get_detector_by_index(start));
                    const auto power = detector->collect_power(scatterer, source);
                    for (size_t index = 0; index < optical_group; ++index)
                        output[offset + start + index] = power.transmitted(compose_optics(diodes->optics, index, false));
                }
            } else {
                for (size_t index = first_detector; index < end_detector; ++index) {
                    auto detector = detector_set->get_detector_by_index(index);
                    output[offset + index] = detector->get_coupling(scatterer, source);
                }
            }
        }
    });

    return {std::move(output), std::move(shape)};
}

std::tuple<std::vector<double>, std::vector<size_t>> Setup::get_measures_chunk(const std::vector<Getter> &getters, size_t begin, size_t end) {
    const bool paired = source_set && source_set->is_sequential;
    prepare_sweep(paired);
    if (getters.empty() || begin >= end || end > total_iterations)
        throw std::invalid_argument("Invalid measure list or chunk bounds.");
    const bool focused = dynamic_cast<FocusedGaussianSourceSet *>(source_set.get()) != nullptr;
    for (const auto getter : getters) {
        if (!getter && !detector_set)
            throw std::runtime_error("A detector_set is required for coupling computations.");
        if (getter && focused)
            throw std::invalid_argument("Use far fields or coupling with GaussianSet.");
    }
    const size_t length = end - begin;
    if (length > std::vector<double>().max_size() / getters.size())
        throw std::length_error("Requested chunk is too large.");
    std::vector<double> output(length * getters.size());
    if (paired) {
        for_each_configuration(length, [&](size_t row) {
            const size_t index = begin + row;
            auto source = source_set->get_source_by_index_sequential(index);
            auto scatterer = scatterer_set->get_scatterer_by_index_sequential(index);
            scatterer->init(source);

            for (size_t measure = 0; measure < getters.size(); ++measure) {
                const auto getter = getters[measure];
                output[measure * length + row] = getter ? std::invoke(getter, *scatterer) : detector_set->get_detector_by_index_sequential(index)->get_coupling(scatterer, source);
            }
        });
        return {std::move(output), {getters.size(), length}};
    }

    const size_t detector_count = detector_set ? detector_set->total_combinations : 1;
    const size_t first_pair = begin / detector_count;
    const size_t last_pair = (end - 1) / detector_count;
    const size_t pair_count = last_pair - first_pair + 1;
    size_t workers = 1;
#ifdef _OPENMP
    workers = static_cast<size_t>(omp_get_max_threads());
#endif
    const bool coupling = std::find(getters.begin(), getters.end(), nullptr) != getters.end();
    const size_t splits = coupling && pair_count < workers ? std::min(detector_count, (workers + pair_count - 1) / pair_count) : 1;
    for_each_configuration(pair_count * splits, [&](size_t task) {
        const size_t pair = first_pair + task / splits;
        const size_t split = task % splits;
        const size_t range_start = pair == first_pair ? begin % detector_count : 0;
        const size_t range_end = pair == last_pair ? (end - 1) % detector_count + 1 : detector_count;
        const size_t first_detector = range_start + (range_end - range_start) * split / splits;
        const size_t end_detector = range_start + (range_end - range_start) * (split + 1) / splits;
        if (first_detector == end_detector)
            return;
        auto source = source_set->get_source_by_index(pair / scatterer_set->total_combinations);
        auto scatterer = scatterer_set->get_scatterer_by_index(pair % scatterer_set->total_combinations);
        scatterer->init(source);
        for (size_t measure = 0; measure < getters.size(); ++measure) {
            const size_t offset = measure * length + pair * detector_count + first_detector - begin;
            if (const auto getter = getters[measure]) {
                std::fill_n(output.begin() + offset, end_detector - first_detector, std::invoke(getter, *scatterer));
            } else if (const auto *diodes = dynamic_cast<const PhotodiodeSet *>(detector_set.get()); diodes && diodes->optical_combinations > 1) {
                size_t index = first_detector;
                while (index < end_detector) {
                    const size_t group = index - index % diodes->optical_combinations;
                    auto detector = std::static_pointer_cast<Photodiode>(diodes->get_detector_by_index(group));
                    const auto power = detector->collect_power(scatterer, source);
                    const size_t group_end = std::min(end_detector, group + diodes->optical_combinations);
                    for (; index < group_end; ++index)
                        output[offset + index - first_detector] = power.transmitted(compose_optics(diodes->optics, index - group, false));
                }
            } else {
                for (size_t index = first_detector; index < end_detector; ++index) {
                    auto detector = detector_set->get_detector_by_index(index);
                    output[offset + index - first_detector] = detector->get_coupling(scatterer, source);
                }
            }
        }
    });
    return {std::move(output), {getters.size(), length}};
}

std::tuple<std::vector<double>, std::vector<size_t>> Setup::get_coupling() {
    return get_measures({nullptr});
}

std::vector<double> Setup::get_coupling_sequential() {
    if (!this->detector_set)
        throw std::runtime_error("A detector_set is required for coupling computations.");

    prepare_sweep(true);
    std::vector<double> output_array(total_iterations);
    for_each_configuration(total_iterations, [&](size_t idx) {
        std::shared_ptr<BaseSource> source_ptr = this->source_set->get_source_by_index_sequential(idx);

        std::shared_ptr<BaseScatterer> scatterer_ptr = this->scatterer_set->get_scatterer_by_index_sequential(idx);

        std::shared_ptr<BaseDetector> detector_ptr = this->detector_set->get_detector_by_index_sequential(idx);

        scatterer_ptr->init(source_ptr);

        output_array[idx] = detector_ptr->get_coupling(scatterer_ptr, source_ptr);
    });

    return output_array;
}

std::tuple<std::vector<double>, std::vector<size_t>> Setup::get_mueller(const std::vector<double> &angles, const std::string &normalization) {
    prepare_sweep(false);

    if (angles.empty())
        throw std::invalid_argument("At least one scattering angle is required.");

    // The scattering-plane response precedes the detector optics.
    auto shape = concatenate_vector(source_set->shape, scatterer_set->shape);
    shape.push_back(angles.size());
    shape.push_back(mueller::components);
    size_t size = 1;

    for (const size_t extent : shape) {
        if (!extent || size > std::vector<double>().max_size() / extent)
            throw std::length_error("Invalid Mueller grid size.");

        size *= extent;
    }

    std::vector<double> output(size);
    const size_t stride = angles.size() * mueller::components;

    for_each_configuration(size / stride, [&](size_t pair) {
        auto source = source_set->get_source_by_index(pair / scatterer_set->total_combinations);
        auto scatterer = scatterer_set->get_scatterer_by_index(pair % scatterer_set->total_combinations);
        scatterer->init(source);
        mueller::evaluate(*scatterer, *source, angles, normalization, std::span<double>(output).subspan(pair * stride, stride));
    });

    return {std::move(output), std::move(shape)};
}

std::tuple<std::vector<complex128>, std::vector<size_t>> Setup::get_farfields(const FibonacciMesh &mesh, const double distance) {
    prepare_sweep(false);
    // Head shape for indexing the source and scatterer grid only
    std::vector<size_t> head_shape = concatenate_vector(this->source_set->shape, this->scatterer_set->shape);

    // Full output shape: [..., 2, sampling]
    std::vector<size_t> array_shape = head_shape;
    array_shape.push_back(2);             // channel: 0 -> theta, 1 -> phi
    array_shape.push_back(mesh.sampling); // samples along the mesh

    const size_t total_iterations = this->source_set->total_combinations * this->scatterer_set->total_combinations;
    const size_t stride_channel = mesh.sampling;    // size of one trace
    const size_t stride_block = 2 * stride_channel; // theta + phi per combo

    // Allocate the full array
    size_t total_size = 1;
    for (size_t d : array_shape)
        total_size *= d;

    std::vector<complex128> output_array(total_size, 0.0);

    debug_printf("get_scatterer_farfields: total_iterations = %zu\n", total_iterations);

    for_each_configuration(total_iterations, [&](size_t idx_flat) {
        size_t i = idx_flat / this->scatterer_set->total_combinations; // source index
        size_t j = idx_flat % this->scatterer_set->total_combinations; // scatterer index

        std::shared_ptr<BaseSource> source_ptr = this->source_set->get_source_by_index(i);
        std::shared_ptr<BaseScatterer> scatterer_ptr = this->scatterer_set->get_scatterer_by_index(j);

        scatterer_ptr->init(source_ptr);

        // Linear index over the head shape only
        size_t idx_head = flatten_multi_index(head_shape, source_ptr->indices, scatterer_ptr->indices);

        // Compute fields
        auto [phi_field, theta_field] = scatterer_ptr->get_unstructured_farfields(mesh, distance, source_ptr);

        if (phi_field.size() != stride_channel || theta_field.size() != stride_channel) {
            std::ostringstream message;
            message << "Far-field size mismatch at configuration " << idx_flat << ": expected " << stride_channel << " samples per component, got " << phi_field.size() << " phi and " << theta_field.size() << " theta samples.";
            throw std::runtime_error(message.str());
        }

        // Write into the last two axes
        size_t base = idx_head * stride_block;

        std::copy(theta_field.begin(), theta_field.end(), output_array.begin() + base + 0 * stride_channel);

        std::copy(phi_field.begin(), phi_field.end(), output_array.begin() + base + 1 * stride_channel);
    });

    debug_printf("get_scatterer_farfields: finished computation\n");
    return std::make_tuple(std::move(output_array), std::move(array_shape));
}
