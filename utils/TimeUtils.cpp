#include "utils/TimeUtils.h"

#include <chrono>
#include <format>
#include <stdexcept>

std::string TimeUtils::format_utc_timestamp(std::chrono::system_clock::time_point tp,
                                            TimestampFormat format) {
    auto duration_since_epoch = tp.time_since_epoch();
    auto duration_us = std::chrono::duration_cast<std::chrono::microseconds>(duration_since_epoch);
    auto subsecond_us = duration_us % std::chrono::seconds(1);

    // Truncating to whole seconds ensures %S below always prints exactly two
    // digits, with no fractional part.  The microsecond remainder then prints
    // in a format-dependent manner.
    auto whole_seconds_tp = std::chrono::time_point_cast<std::chrono::seconds>(tp);

    switch (format) {
        case TimestampFormat::FileName:
            return std::format("{:%Y%m%d_%H%M%S}_{:06d}", whole_seconds_tp, subsecond_us.count());

        case TimestampFormat::FileInternal:
            return std::format("{:%Y-%m-%d %H:%M:%S}.{:06d}", whole_seconds_tp,
                               subsecond_us.count());
    }
    throw std::invalid_argument("Unknown TimestampFormat");
}