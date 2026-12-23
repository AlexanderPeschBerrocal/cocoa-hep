#ifndef COCOA_JSON_NUMBERS_HH
#define COCOA_JSON_NUMBERS_HH

#include <json/json.h>

#include <string>
#include <vector>

// Numbers of a parsed JSON document that are written as nonzero but were read
// as 0 because they are too small for a double ("1e-400"). A setting for which
// 0 means "off" was switched off that way without a message (issue #289).
// The parsed value cannot tell, so the literal in the text is read: `text` is
// the document `value` was parsed from. One message per number, with its path.
inline void CheckNumberUnderflow(const Json::Value &value, const std::string &path, const std::string &text,
                                 std::vector<std::string> &errors)
{
	if (value.isObject())
	{
		for (const std::string &key : value.getMemberNames())
			CheckNumberUnderflow(value[key], path.empty() ? key : path + "." + key, text, errors);
	}
	else if (value.isArray())
	{
		for (Json::ArrayIndex i = 0; i < value.size(); ++i)
			CheckNumberUnderflow(value[i], path + "[" + std::to_string(i) + "]", text, errors);
	}
	else if (value.isNumeric() && value.asDouble() == 0)
	{
		// JsonCpp counts the offsets after a byte-order mark.
		const std::size_t start = text.compare(0, 3, "\xEF\xBB\xBF") == 0 ? 3 : 0;
		const std::string literal = text.substr(start + value.getOffsetStart(),
		                                        value.getOffsetLimit() - value.getOffsetStart());
		const std::string mantissa = literal.substr(0, literal.find_first_of("eE"));
		if (mantissa.find_first_of("123456789") != std::string::npos)
			errors.push_back("'" + path + "' is " + literal + ", which is too small for a double and would be "
			                 "read as 0; write 0 if that is meant");
	}
}

#endif
