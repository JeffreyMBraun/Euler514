#pragma once

#include <chrono>
#include <string>

class TimeUtils {
public:
    // Prevent instantiation
    TimeUtils() = delete;

    enum class TimestampFormat { FileName, FileInternal };

    // Formats a time_point (interpreted as UTC) as a string with microsecond precision.
    //
    // Example output for 2026-07-12 14:30:22.123456 UTC:
    //   FileName:     20260712_143022_123456
    //   FileInternal: 2026-07-12 14:30:22.123456
    static std::string format_utc_timestamp(std::chrono::system_clock::time_point tp,
                                            TimestampFormat format);
};