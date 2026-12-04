#include "gds2geo/io/atomic_write.hpp"
#include "file_write_support.hpp"

#include <ostream>

namespace gds2geo::io {
namespace {

[[nodiscard]] std::string single_file_write_error(
    const detail::StreamWriteResult& result) {
    switch (result.failure) {
        case detail::StreamWriteFailure::none:
            return {};
        case detail::StreamWriteFailure::create:
            return "cannot create the temporary output file";
        case detail::StreamWriteFailure::producer:
            return result.producer_error;
        case detail::StreamWriteFailure::write:
            return "failed while writing the temporary output file";
        case detail::StreamWriteFailure::close:
            return "failed while closing the temporary output file";
    }
    return "failed while writing the temporary output file";
}

}  // namespace

WriteResult atomic_write_text(const std::filesystem::path& destination, std::string_view content) {
    return atomic_write_streamed(destination, [content](std::ostream& output) {
        output.write(content.data(), static_cast<std::streamsize>(content.size()));
        return std::string{};
    });
}

WriteResult atomic_write_streamed(
    const std::filesystem::path& destination,
    const SingleStreamWriter& writer,
    const SingleFileVerifier& verifier) {
    if (destination.empty() || destination.filename().empty()) {
        return {{} /* written */, "destination must name a file"};
    }

    std::error_code directory_error;
    auto directory = destination.parent_path();
    if (directory.empty()) {
        directory = std::filesystem::current_path(directory_error);
        if (directory_error) {
            return {{} /* written */, "cannot resolve the current directory: " + directory_error.message()};
        }
    }
    if (!std::filesystem::is_directory(directory, directory_error) || directory_error) {
        return {{} /* written */, "destination directory does not exist or is not accessible"};
    }

    const auto destination_inspection =
        detail::inspect_destination(destination, "output");
    if (!destination_inspection.error.empty()) {
        return {{} /* written */, destination_inspection.error};
    }

    auto generator = detail::make_path_generator();
    const auto temporary = detail::unique_sibling(destination, ".tmp.", generator);
    if (temporary.empty()) {
        return {{} /* written */, "could not reserve a temporary output name"};
    }

    try {
        const auto write_result = detail::write_stream_file(temporary, writer);
        if (!write_result.succeeded()) {
            detail::remove_exact(temporary);
            return {{} /* written */, single_file_write_error(write_result)};
        }

        if (verifier) {
            const auto error = verifier(temporary);
            if (!error.empty()) {
                detail::remove_exact(temporary);
                return {{} /* written */, "temporary output validation failed: " + error};
            }
        }

        const auto replace_error = detail::replace_file(temporary, destination);
        if (!replace_error.empty()) {
            detail::remove_exact(temporary);
            return {{} /* written */, "cannot replace the destination file: " + replace_error};
        }
        return {true, {}};
    } catch (...) {
        detail::remove_exact(temporary);
        throw;
    }
}

}  // namespace gds2geo::io
