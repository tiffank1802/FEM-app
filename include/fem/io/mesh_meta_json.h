#pragma once

#include <fem/contracts/mesh_meta.h>

#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <istream>
#include <iterator>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace fem {

namespace detail {

/// Minimal JSON value used by the mesh sidecar reader.
///
/// Object members are kept as a vector of pairs so that the type stays
/// complete while it is being defined and so that duplicate keys can be
/// detected instead of silently overwritten.
struct JsonValue {
  enum class Type { Null, Bool, Number, String, Object, Array };

  Type type = Type::Null;
  bool bool_value = false;
  double number_value = 0.0;
  std::string string_value;
  std::vector<std::pair<std::string, JsonValue>> object;
  std::vector<JsonValue> array;
};

/// Recursive-descent JSON parser for the sidecar format.
///
/// Supports the complete JSON grammar (objects, arrays, strings with escapes,
/// numbers, booleans, null) so that malformed input is reported precisely
/// instead of being half-read. Error messages carry the line and column of the
/// offending character.
class JsonParser {
public:
  explicit JsonParser(std::string_view text) : text_(text) {}

  JsonValue parse_document() {
    skip_whitespace();
    JsonValue value = parse_value();
    skip_whitespace();
    if (!at_end()) {
      fail("unexpected trailing characters after the top-level value");
    }
    return value;
  }

private:
  [[noreturn]] void fail(const std::string &message) const {
    std::size_t line = 1;
    std::size_t column = 1;
    const std::size_t last = pos_ < text_.size() ? pos_ : text_.size();
    for (std::size_t i = 0; i < last; ++i) {
      if (text_[i] == '\n') {
        ++line;
        column = 1;
      } else {
        ++column;
      }
    }
    throw std::runtime_error("malformed JSON at line " + std::to_string(line) +
                             ", column " + std::to_string(column) + ": " + message);
  }

  bool at_end() const { return pos_ >= text_.size(); }

  bool peek_is(char expected) const { return !at_end() && text_[pos_] == expected; }

  void skip_whitespace() {
    while (!at_end()) {
      const char c = text_[pos_];
      if (c != ' ' && c != '\t' && c != '\n' && c != '\r') {
        return;
      }
      ++pos_;
    }
  }

  void consume(char expected) {
    skip_whitespace();
    if (at_end() || text_[pos_] != expected) {
      fail(std::string("expected '") + expected + "'");
    }
    ++pos_;
  }

  void expect_literal(std::string_view literal) {
    if (text_.substr(pos_, literal.size()) != literal) {
      fail("invalid literal, expected \"" + std::string(literal) + "\"");
    }
    pos_ += literal.size();
  }

  static bool is_digit(char c) { return c >= '0' && c <= '9'; }

  JsonValue parse_value() {
    skip_whitespace();
    if (at_end()) {
      fail("unexpected end of input");
    }
    const char c = text_[pos_];
    switch (c) {
    case '{':
      return parse_object();
    case '[':
      return parse_array();
    case '"': {
      JsonValue value;
      value.type = JsonValue::Type::String;
      value.string_value = parse_string();
      return value;
    }
    case 't': {
      expect_literal("true");
      JsonValue value;
      value.type = JsonValue::Type::Bool;
      value.bool_value = true;
      return value;
    }
    case 'f': {
      expect_literal("false");
      JsonValue value;
      value.type = JsonValue::Type::Bool;
      value.bool_value = false;
      return value;
    }
    case 'n': {
      expect_literal("null");
      return JsonValue{};
    }
    default:
      if (c == '-' || is_digit(c)) {
        return parse_number();
      }
      fail(std::string("unexpected character '") + c + "'");
    }
  }

  JsonValue parse_object() {
    JsonValue value;
    value.type = JsonValue::Type::Object;
    consume('{');
    skip_whitespace();
    if (peek_is('}')) {
      ++pos_;
      return value;
    }
    while (true) {
      skip_whitespace();
      if (!peek_is('"')) {
        fail("expected a string key");
      }
      std::string key = parse_string();
      consume(':');
      JsonValue member = parse_value();
      for (const auto &entry : value.object) {
        if (entry.first == key) {
          fail("duplicate object key \"" + key + "\"");
        }
      }
      value.object.emplace_back(std::move(key), std::move(member));
      skip_whitespace();
      if (peek_is(',')) {
        ++pos_;
        continue;
      }
      if (peek_is('}')) {
        ++pos_;
        return value;
      }
      fail("expected ',' or '}' after an object member");
    }
  }

  JsonValue parse_array() {
    JsonValue value;
    value.type = JsonValue::Type::Array;
    consume('[');
    skip_whitespace();
    if (peek_is(']')) {
      ++pos_;
      return value;
    }
    while (true) {
      value.array.push_back(parse_value());
      skip_whitespace();
      if (peek_is(',')) {
        ++pos_;
        continue;
      }
      if (peek_is(']')) {
        ++pos_;
        return value;
      }
      fail("expected ',' or ']' after an array element");
    }
  }

  std::string parse_string() {
    consume('"');
    std::string result;
    while (true) {
      if (at_end()) {
        fail("unterminated string");
      }
      const unsigned char c = static_cast<unsigned char>(text_[pos_++]);
      if (c == '"') {
        return result;
      }
      if (c == '\\') {
        if (at_end()) {
          fail("unterminated escape sequence");
        }
        const char escape = text_[pos_++];
        switch (escape) {
        case '"':
          result += '"';
          break;
        case '\\':
          result += '\\';
          break;
        case '/':
          result += '/';
          break;
        case 'b':
          result += '\b';
          break;
        case 'f':
          result += '\f';
          break;
        case 'n':
          result += '\n';
          break;
        case 'r':
          result += '\r';
          break;
        case 't':
          result += '\t';
          break;
        case 'u':
          append_unicode_escape(result);
          break;
        default:
          fail(std::string("invalid escape sequence '\\") + escape + "'");
        }
      } else if (c < 0x20) {
        fail("unescaped control character in string");
      } else {
        result += static_cast<char>(c);
      }
    }
  }

  static void append_utf8(std::string &out, unsigned int code) {
    if (code <= 0x7F) {
      out += static_cast<char>(code);
    } else if (code <= 0x7FF) {
      out += static_cast<char>(0xC0 | (code >> 6));
      out += static_cast<char>(0x80 | (code & 0x3F));
    } else if (code <= 0xFFFF) {
      out += static_cast<char>(0xE0 | (code >> 12));
      out += static_cast<char>(0x80 | ((code >> 6) & 0x3F));
      out += static_cast<char>(0x80 | (code & 0x3F));
    } else {
      out += static_cast<char>(0xF0 | (code >> 18));
      out += static_cast<char>(0x80 | ((code >> 12) & 0x3F));
      out += static_cast<char>(0x80 | ((code >> 6) & 0x3F));
      out += static_cast<char>(0x80 | (code & 0x3F));
    }
  }

  unsigned int parse_hex4() {
    if (pos_ + 4 > text_.size()) {
      fail("truncated \\u escape");
    }
    unsigned int code = 0;
    for (int i = 0; i < 4; ++i) {
      const char c = text_[pos_++];
      code <<= 4;
      if (c >= '0' && c <= '9') {
        code |= static_cast<unsigned int>(c - '0');
      } else if (c >= 'a' && c <= 'f') {
        code |= static_cast<unsigned int>(c - 'a' + 10);
      } else if (c >= 'A' && c <= 'F') {
        code |= static_cast<unsigned int>(c - 'A' + 10);
      } else {
        fail("invalid hexadecimal digit in \\u escape");
      }
    }
    return code;
  }

  void append_unicode_escape(std::string &out) {
    unsigned int code = parse_hex4();
    if (code >= 0xD800 && code <= 0xDBFF) {
      if (pos_ + 1 >= text_.size() || text_[pos_] != '\\' || text_[pos_ + 1] != 'u') {
        fail("unpaired high surrogate in \\u escape");
      }
      pos_ += 2;
      const unsigned int low = parse_hex4();
      if (low < 0xDC00 || low > 0xDFFF) {
        fail("invalid low surrogate in \\u escape");
      }
      code = 0x10000 + ((code - 0xD800) << 10) + (low - 0xDC00);
    } else if (code >= 0xDC00 && code <= 0xDFFF) {
      fail("unpaired low surrogate in \\u escape");
    }
    append_utf8(out, code);
  }

  JsonValue parse_number() {
    const std::size_t start = pos_;
    if (peek_is('-')) {
      ++pos_;
    }
    if (at_end() || !is_digit(text_[pos_])) {
      fail("expected a digit");
    }
    if (text_[pos_] == '0') {
      ++pos_;
    } else {
      while (!at_end() && is_digit(text_[pos_])) {
        ++pos_;
      }
    }
    if (peek_is('.')) {
      ++pos_;
      if (at_end() || !is_digit(text_[pos_])) {
        fail("expected a digit after the decimal point");
      }
      while (!at_end() && is_digit(text_[pos_])) {
        ++pos_;
      }
    }
    if (peek_is('e') || peek_is('E')) {
      ++pos_;
      if (peek_is('+') || peek_is('-')) {
        ++pos_;
      }
      if (at_end() || !is_digit(text_[pos_])) {
        fail("expected a digit in the exponent");
      }
      while (!at_end() && is_digit(text_[pos_])) {
        ++pos_;
      }
    }

    const std::string literal(text_.substr(start, pos_ - start));
    char *end = nullptr;
    const double parsed = std::strtod(literal.c_str(), &end);
    if (end != literal.c_str() + literal.size()) {
      fail("invalid number literal");
    }
    JsonValue value;
    value.type = JsonValue::Type::Number;
    value.number_value = parsed;
    return value;
  }

  std::string_view text_;
  std::size_t pos_ = 0;
};

/// Returns the member named @p key, or nullptr when it is absent.
inline const JsonValue *find_member(const JsonValue &object, std::string_view key) {
  for (const auto &entry : object.object) {
    if (entry.first == key) {
      return &entry.second;
    }
  }
  return nullptr;
}

inline const std::string &expect_string(const JsonValue &value, const std::string &where) {
  if (value.type != JsonValue::Type::String) {
    throw std::runtime_error("malformed mesh metadata JSON: \"" + where +
                             "\" must be a string");
  }
  return value.string_value;
}

/// Parses a decimal group id such as "1" into @p id.
inline unsigned int parse_group_id(const std::string &text, const std::string &where) {
  if (text.empty()) {
    throw std::runtime_error("malformed mesh metadata JSON: \"" + where +
                             "\" has an empty id");
  }
  constexpr auto max = std::numeric_limits<unsigned int>::max();
  unsigned int id = 0;
  for (const char c : text) {
    if (c < '0' || c > '9') {
      throw std::runtime_error("malformed mesh metadata JSON: \"" + where + "\" id \"" +
                               text + "\" is not a non-negative integer");
    }
    const auto digit = static_cast<unsigned int>(c - '0');
    if (id > (max - digit) / 10) {
      throw std::runtime_error("malformed mesh metadata JSON: \"" + where + "\" id \"" +
                               text + "\" does not fit in an unsigned int");
    }
    id = id * 10 + digit;
  }
  return id;
}

inline void read_name_map(const JsonValue &object, const std::string &key,
                          std::map<unsigned int, std::string> &out) {
  if (object.type != JsonValue::Type::Object) {
    throw std::runtime_error("malformed mesh metadata JSON: \"" + key +
                             "\" must be an object mapping ids to names");
  }
  for (const auto &entry : object.object) {
    const unsigned int id = parse_group_id(entry.first, key);
    const std::string &name = expect_string(entry.second, key + "." + entry.first);
    if (!out.emplace(id, name).second) {
      throw std::runtime_error("malformed mesh metadata JSON: \"" + key +
                               "\" lists id " + std::to_string(id) + " more than once");
    }
  }
}

/// Converts a parsed JSON document into MeshMeta, validating the sidecar schema.
inline MeshMeta mesh_meta_from_json(const JsonValue &root) {
  if (root.type != JsonValue::Type::Object) {
    throw std::runtime_error(
        "malformed mesh metadata JSON: the top-level value must be an object");
  }

  MeshMeta meta;
  if (const JsonValue *source = find_member(root, "source")) {
    meta.source = expect_string(*source, "source");
  }
  if (meta.source.empty()) {
    throw std::runtime_error("malformed mesh metadata JSON: \"source\" is missing or empty");
  }
  if (const JsonValue *unit = find_member(root, "unit")) {
    meta.unit = expect_string(*unit, "unit");
  }
  if (const JsonValue *boundaries = find_member(root, "boundary_names")) {
    read_name_map(*boundaries, "boundary_names", meta.boundary_names);
  }
  if (const JsonValue *materials = find_member(root, "material_names")) {
    read_name_map(*materials, "material_names", meta.material_names);
  }

  std::ostringstream error;
  if (!meta.validate(error)) {
    std::string reason = error.str();
    while (!reason.empty() && (reason.back() == '\n' || reason.back() == ' ')) {
      reason.pop_back();
    }
    throw std::runtime_error("malformed mesh metadata JSON: " + reason);
  }
  return meta;
}

} // namespace detail

/// Reads a mesh metadata sidecar from an open stream.
///
/// The sidecar format is an object with string fields `source` and `unit` and
/// objects mapping string ids to names for `boundary_names` and
/// `material_names`. A missing `unit` defaults to "mm"; the name maps may be
/// absent. The result must also pass MeshMeta::validate, so an unknown unit or
/// an empty name is rejected. Anything that does not match the schema,
/// including malformed JSON, is rejected with std::runtime_error.
///
/// @throws std::runtime_error when the stream cannot be read or is malformed.
inline MeshMeta read_mesh_meta_json(std::istream &input) {
  const std::string text((std::istreambuf_iterator<char>(input)),
                         std::istreambuf_iterator<char>());
  if (input.bad()) {
    throw std::runtime_error("cannot read mesh metadata from stream");
  }
  detail::JsonParser parser(text);
  const detail::JsonValue root = parser.parse_document();
  return detail::mesh_meta_from_json(root);
}

/// Reads a mesh metadata sidecar from a JSON file.
///
/// @throws std::runtime_error when the file cannot be opened or is malformed.
inline MeshMeta read_mesh_meta_json(const std::string &path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("cannot open mesh metadata file: " + path);
  }
  try {
    return read_mesh_meta_json(input);
  } catch (const std::runtime_error &error) {
    throw std::runtime_error(path + ": " + error.what());
  }
}

} // namespace fem
