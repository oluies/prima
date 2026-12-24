# Third-party headers

Vendored unmodified, used by the tests only; the library includes neither.

| Header | Project and version | Licence | Source | SHA-256 |
| --- | --- | --- | --- | --- |
| `catch/catch.hpp` | Catch2 v2.13.7, single header | BSL-1.0 | <https://github.com/catchorg/Catch2/releases/download/v2.13.7/catch.hpp> | `ea379c4a3cb5799027b1eb451163dff065a3d641aaba23bf4e24ee6b536bd9bc` |
| `nlohmann/json.hpp` | nlohmann/json v3.11.3, single header | MIT | <https://github.com/nlohmann/json/releases/download/v3.11.3/json.hpp> | `9bea4c8066ef4a1c206b2be5a36302f8926f7fdc6087af5d20b417d0cf103ea6` |

Catch2 2.13.7 is the version DuckDB vendors. Each file carries its licence in its header
comment. To check a copy:

```bash
shasum -a 256 catch/catch.hpp nlohmann/json.hpp
```
