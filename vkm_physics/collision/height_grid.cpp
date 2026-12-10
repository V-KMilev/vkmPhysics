#include "vkm_physics/collision/height_grid.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "vkm_log/assert.h"

#include "vkm_physics/detail/serial.h"
#include "vkm_physics/geometry/bounds.h"

namespace Vkm::Physics {

namespace {

constexpr uint32_t BLOCK = 8;  ///< Squares a side of a block, whose bound a query tests before its squares: a grid of 512 squares a side has 4,096.

bool squaresOver(
    float low,
    float high,
    float half,
    float spacing,
    uint32_t squares,
    uint32_t& first,
    uint32_t& last
) {
    // The side's squares start half below zero; false when the span covers none of them.
    const float from = (low + half) / spacing;
    const float to   = (high + half) / spacing;
    if (to < 0.0f || from > static_cast<float>(squares)) return false;
    const float top = static_cast<float>(squares - 1);
    first = static_cast<uint32_t>(std::clamp(std::floor(from), 0.0f, top));
    last  = static_cast<uint32_t>(std::clamp(std::floor(to), 0.0f, top));
    return true;
}

} // namespace

HeightGrid::HeightGrid() = default;

HeightGrid::HeightGrid(std::vector<float> heights, uint32_t resolution, float spacing)
    : m_heights(std::move(heights))
    , m_resolution(resolution)
    , m_spacing(spacing)
{
    VKM_ASSERT(
        resolution >= 2 && m_heights.size() == static_cast<size_t>(resolution) * resolution,
        "a height grid %u points a side holds %zu heights",
        resolution,
        m_heights.size()
    );
    VKM_ASSERT(
        spacing > 0.0f && std::isfinite(spacing),
        "a height grid's spacing is a length past zero, not %f",
        spacing
    );
    // Held as long as the grid, so none of the room a caller grew them in.
    m_heights.shrink_to_fit();

    const uint32_t squares = resolution - 1;
    m_half         = 0.5f * static_cast<float>(squares) * spacing;
    m_blocksAcross = (squares + BLOCK - 1) / BLOCK;
    m_blocks.assign(static_cast<size_t>(m_blocksAcross) * m_blocksAcross, glm::vec2(0.0f));

    // A block's points run from its first square's to its last square's far corner, so neighbors share an edge.
    float low  = std::numeric_limits<float>::max();
    float high = -std::numeric_limits<float>::max();
    for (uint32_t bj = 0; bj < m_blocksAcross; ++bj) {
        for (uint32_t bi = 0; bi < m_blocksAcross; ++bi) {
            glm::vec2 range(std::numeric_limits<float>::max(), -std::numeric_limits<float>::max());
            for (uint32_t j = bj * BLOCK; j <= std::min((bj + 1) * BLOCK, squares); ++j) {
                for (uint32_t i = bi * BLOCK; i <= std::min((bi + 1) * BLOCK, squares); ++i) {
                    const float height = m_heights[static_cast<size_t>(j) * resolution + i];
                    VKM_ASSERT(
                        std::isfinite(height),
                        "a height grid's height at (%u, %u) is not finite",
                        i,
                        j
                    );
                    range.x = std::min(range.x, height);
                    range.y = std::max(range.y, height);
                }
            }
            m_blocks[static_cast<size_t>(bj) * m_blocksAcross + bi] = range;
            low  = std::min(low, range.x);
            high = std::max(high, range.y);
        }
    }
    m_bounds = {glm::vec3(-m_half, low, -m_half), glm::vec3(m_half, high, m_half)};
    m_serial = nextSerial();
}

HeightGrid::~HeightGrid() = default;

HeightGrid::HeightGrid(HeightGrid && other) noexcept
    : m_heights(std::move(other.m_heights))
    , m_blocks(std::move(other.m_blocks))
    , m_resolution(std::exchange(other.m_resolution, 0u))
    , m_blocksAcross(std::exchange(other.m_blocksAcross, 0u))
    , m_spacing(std::exchange(other.m_spacing, 0.0f))
    , m_half(std::exchange(other.m_half, 0.0f))
    , m_bounds(std::exchange(other.m_bounds, AABB{}))
    , m_serial(std::exchange(other.m_serial, 0u))
{
    other.m_heights.clear();
    other.m_blocks.clear();
}

HeightGrid& HeightGrid::operator=(HeightGrid && other) noexcept {
    if (this == &other) return *this;
    m_heights      = std::move(other.m_heights);
    m_blocks       = std::move(other.m_blocks);
    m_resolution   = std::exchange(other.m_resolution, 0u);
    m_blocksAcross = std::exchange(other.m_blocksAcross, 0u);
    m_spacing      = std::exchange(other.m_spacing, 0.0f);
    m_half         = std::exchange(other.m_half, 0.0f);
    m_bounds       = std::exchange(other.m_bounds, AABB{});
    m_serial       = std::exchange(other.m_serial, 0u);
    other.m_heights.clear();
    other.m_blocks.clear();
    return *this;
}

uint32_t HeightGrid::triangleCount() const {
    const uint32_t squares = m_resolution < 2 ? 0 : m_resolution - 1;
    return 2 * squares * squares;
}

size_t HeightGrid::bytes() const {
    return m_heights.capacity() * sizeof(float) + m_blocks.capacity() * sizeof(glm::vec2);
}

void HeightGrid::corners(uint32_t triangle, glm::vec3* out) const {
    const uint32_t squares = m_resolution - 1;
    const uint32_t square  = triangle / 2;
    const uint32_t i       = square % squares;
    const uint32_t j       = square / squares;
    const auto point = [&](uint32_t x, uint32_t z) {
        const float height = m_heights[static_cast<size_t>(z) * m_resolution + x];
        return glm::vec3(
            static_cast<float>(x) * m_spacing - m_half,
            height,
            static_cast<float>(z) * m_spacing - m_half
        );
    };
    out[0] = point(i, j);
    if (triangle % 2 == 0) {
        out[1] = point(i + 1, j + 1);
        out[2] = point(i + 1, j);
    } else {
        out[1] = point(i, j + 1);
        out[2] = point(i + 1, j + 1);
    }
}

template <typename Meets>
void HeightGrid::forEachSquare(const AABB& reach, const Meets& meets, std::vector<uint32_t>& out) const {
    if (m_resolution < 2) return;
    const uint32_t squares = m_resolution - 1;
    uint32_t i0 = 0, i1 = 0, j0 = 0, j1 = 0;
    if (!squaresOver(reach.min.x, reach.max.x, m_half, m_spacing, squares, i0, i1)) return;
    if (!squaresOver(reach.min.z, reach.max.z, m_half, m_spacing, squares, j0, j1)) return;

    const auto x = [&](uint32_t i) { return static_cast<float>(i) * m_spacing - m_half; };
    const auto height = [&](uint32_t i, uint32_t j) {
        return m_heights[static_cast<size_t>(j) * m_resolution + i];
    };
    for (uint32_t bj = j0 / BLOCK; bj <= j1 / BLOCK; ++bj) {
        for (uint32_t bi = i0 / BLOCK; bi <= i1 / BLOCK; ++bi) {
            const glm::vec2 range = m_blocks[static_cast<size_t>(bj) * m_blocksAcross + bi];
            const uint32_t  last  = std::min((bi + 1) * BLOCK, squares);
            const uint32_t  lastJ = std::min((bj + 1) * BLOCK, squares);
            const glm::vec3 blockLow(x(bi * BLOCK), range.x, x(bj * BLOCK));
            const glm::vec3 blockHigh(x(last), range.y, x(lastJ));
            if (!meets(blockLow, blockHigh)) continue;

            for (uint32_t j = std::max(j0, bj * BLOCK); j <= std::min(j1, lastJ - 1); ++j) {
                for (uint32_t i = std::max(i0, bi * BLOCK); i <= std::min(i1, last - 1); ++i) {
                    const float a = height(i, j);
                    const float b = height(i + 1, j);
                    const float c = height(i, j + 1);
                    const float d = height(i + 1, j + 1);
                    const glm::vec3 low(x(i), std::min(std::min(a, b), std::min(c, d)), x(j));
                    const glm::vec3 high(x(i + 1), std::max(std::max(a, b), std::max(c, d)), x(j + 1));
                    if (!meets(low, high)) continue;
                    const uint32_t square = j * squares + i;
                    out.push_back(2 * square);
                    out.push_back(2 * square + 1);
                }
            }
        }
    }
}

void HeightGrid::trianglesIn(const AABB& box, std::vector<uint32_t>& out) const {
    const auto overlaps = [&](const glm::vec3& low, const glm::vec3& high) {
        return box.overlaps(AABB{low, high});
    };
    forEachSquare(box, overlaps, out);
}

void HeightGrid::trianglesAlong(
    const glm::vec3& origin,
    const glm::vec3& dir,
    float length,
    float grow,
    std::vector<uint32_t>& out
) const {
    const glm::vec3 end = origin + dir * length;
    const glm::vec3 reach(grow);
    const glm::vec3 inverse = 1.0f / dir;
    const auto passes = [&](const glm::vec3& low, const glm::vec3& high) {
        return rayMeetsBox(origin, inverse, low - reach, high + reach, length);
    };
    forEachSquare(AABB{glm::min(origin, end) - reach, glm::max(origin, end) + reach}, passes, out);
}

} // namespace Vkm::Physics
