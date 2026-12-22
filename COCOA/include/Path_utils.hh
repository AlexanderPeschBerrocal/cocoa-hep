#ifndef COCOA_PATH_UTILS_HH
#define COCOA_PATH_UTILS_HH

#include <filesystem>
#include <string>
#include <system_error>

// Two paths name the same file: the same existing file (also through a
// symbolic or hard link), or the same location once made absolute and
// normalised (also "./a/../b" and relative paths).
inline bool SameFile(const std::string &a, const std::string &b)
{
	namespace fs = std::filesystem;
	std::error_code error;
	if (fs::exists(a, error) && fs::exists(b, error))
		return fs::equivalent(a, b, error);
	const fs::path x = fs::weakly_canonical(fs::absolute(a, error), error);
	const fs::path y = fs::weakly_canonical(fs::absolute(b, error), error);
	return !error && x == y;
}

#endif
