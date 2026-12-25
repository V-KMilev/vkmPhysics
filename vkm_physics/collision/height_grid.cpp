#include "vkm_physics/collision/height_grid.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <utility>

#include "vkm_log/assert.h"

#include "vkm_physics/detail/serial.h"
#include "vkm_physics/geometry/bounds.h"

namespace Vkm::Physics {

namespace {

constexpr uint32_t BLOCK = 8;  ///< Squares along one side of a HeightGrid::Block
static_assert(BLOCK * BLOCK <= 64, "HeightGrid::Block::changed holds a bit for each square of a block");

bool squaresOver(
    float low,
    float high,
    float half,
    float spacing,
    uint32_t squares,
    uint32_t& first,
    uint32_t& last
) {
    // The squares start at -half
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
    m_heights.shrink_to_fit();

    const uint32_t squares = resolution - 1;
    m_half         = 0.5f * static_cast<float>(squares) * spacing;
    m_blocksAcross = (squares + BLOCK - 1) / BLOCK;
    m_bounds       = {glm::vec3(-m_half, 0.0f, -m_half), glm::vec3(m_half, 0.0f, m_half)};
    m_serial       = nextSerial();
    m_built        = m_serial;
    m_blocks.assign(static_cast<size_t>(m_blocksAcross) * m_blocksAcross, Block{0.0f, 0.0f, m_serial, 0, ~uint64_t{0}});
    boundWritten();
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
    , m_built(std::exchange(other.m_built, 0u))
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
    m_built        = std::exchange(other.m_built, 0u);
    other.m_heights.clear();
    other.m_blocks.clear();
    return *this;
}

void HeightGrid::write(const std::vector<float>& heights, const std::vector<Region>& regions) {
    VKM_ASSERT(
        heights.size() == m_heights.size(),
        "a height grid %u points a side is written from %zu heights",
        m_resolution,
        heights.size()
    );
    for (const Region& region : regions) {
        VKM_ASSERT(
            region.first.x <= region.last.x && region.first.y <= region.last.y
                && region.last.x < m_resolution && region.last.y < m_resolution,
            "a height grid %u points a side is written from (%u, %u) to (%u, %u)",
            m_resolution,
            region.first.x,
            region.first.y,
            region.last.x,
            region.last.y
        );
    }
    const uint32_t squares = m_resolution - 1;

    // Bit by bit, so that a grid written to has the same bits as one built from the new heights. Every point is compared before any is copied, because regions may overlap.
    uint64_t written = 0;
    const auto moved = [&](uint32_t i, uint32_t j) {
        // A point moves the squares around it, of which those on a block's edge belong to the next block too.
        for (uint32_t sj = j > 0 ? j - 1 : 0; sj <= std::min(j, squares - 1); ++sj) {
            for (uint32_t si = i > 0 ? i - 1 : 0; si <= std::min(i, squares - 1); ++si) {
                Block& block = m_blocks[static_cast<size_t>(sj / BLOCK) * m_blocksAcross + si / BLOCK];
                if (block.serial != written) {
                    block.before  = block.serial;
                    block.serial  = written;
                    block.changed = 0;
                }
                block.changed |= uint64_t{1} << ((sj % BLOCK) * BLOCK + si % BLOCK);
            }
        }
    };
    for (const Region& region : regions) {
        for (uint32_t j = region.first.y; j <= region.last.y; ++j) {
            for (uint32_t i = region.first.x; i <= region.last.x; ++i) {
                const size_t at = static_cast<size_t>(j) * m_resolution + i;
                if (std::memcmp(&m_heights[at], &heights[at], sizeof(float)) == 0) continue;
                if (written == 0) written = nextSerial();
                moved(i, j);
            }
        }
    }
    if (written == 0) return;
    for (const Region& region : regions) {
        for (uint32_t j = region.first.y; j <= region.last.y; ++j) {
            const size_t at = static_cast<size_t>(j) * m_resolution + region.first.x;
            std::memcpy(&m_heights[at], &heights[at], (region.last.x - region.first.x + 1) * sizeof(float));
        }
    }
    m_serial = written;
    boundWritten();
}

void HeightGrid::boundWritten() {
    const uint32_t squares = m_resolution - 1;
    for (uint32_t bj = 0; bj < m_blocksAcross; ++bj) {
        for (uint32_t bi = 0; bi < m_blocksAcross; ++bi) {
            Block& block = m_blocks[static_cast<size_t>(bj) * m_blocksAcross + bi];
            if (block.serial != m_serial) continue;

            float low  = std::numeric_limits<float>::max();
            float high = -std::numeric_limits<float>::max();
            for (uint32_t j = bj * BLOCK; j <= std::min((bj + 1) * BLOCK, squares); ++j) {
                for (uint32_t i = bi * BLOCK; i <= std::min((bi + 1) * BLOCK, squares); ++i) {
                    const float height = m_heights[static_cast<size_t>(j) * m_resolution + i];
                    VKM_ASSERT(
                        std::isfinite(height),
                        "a height grid's height at (%u, %u) is not finite",
                        i,
                        j
                    );
                    low  = std::min(low, height);
                    high = std::max(high, height);
                }
            }
            block.low  = low;
            block.high = high;
        }
    }

    float low  = std::numeric_limits<float>::max();
    float high = -std::numeric_limits<float>::max();
    for (const Block& block : m_blocks) {
        low  = std::min(low, block.low);
        high = std::max(high, block.high);
    }
    m_bounds.min.y = low;
    m_bounds.max.y = high;
}

uint32_t HeightGrid::triangleCount() const {
    const uint32_t squares = m_resolution < 2 ? 0 : m_resolution - 1;
    return 2 * squares * squares;
}

size_t HeightGrid::bytes() const {
    return m_heights.capacity() * sizeof(float) + m_blocks.capacity() * sizeof(Block);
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

bool HeightGrid::squaresUnder(const AABB& reach, glm::uvec2& first, glm::uvec2& last) const {
    if (m_resolution < 2) return false;
    const uint32_t squares = m_resolution - 1;
    return squaresOver(reach.min.x, reach.max.x, m_half, m_spacing, squares, first.x, last.x)
        && squaresOver(reach.min.z, reach.max.z, m_half, m_spacing, squares, first.y, last.y);
}

uint64_t HeightGrid::serialUnder(const AABB& box) const {
    glm::uvec2 first;
    glm::uvec2 last;
    if (!squaresUnder(box, first, last)) return 0;
    uint64_t newest = 0;
    for (uint32_t bj = first.y / BLOCK; bj <= last.y / BLOCK; ++bj) {
        for (uint32_t bi = first.x / BLOCK; bi <= last.x / BLOCK; ++bi) {
            // The squares of the box in this block, as Block::changed counts them.
            const uint32_t fromI = std::max(first.x, bi * BLOCK) - bi * BLOCK;
            const uint32_t toI   = std::min(last.x, bi * BLOCK + BLOCK - 1) - bi * BLOCK;
            const uint32_t fromJ = std::max(first.y, bj * BLOCK) - bj * BLOCK;
            const uint32_t toJ   = std::min(last.y, bj * BLOCK + BLOCK - 1) - bj * BLOCK;
            const uint64_t row   = ((uint64_t{1} << (toI - fromI + 1)) - 1) << fromI;
            uint64_t under = 0;
            for (uint32_t j = fromJ; j <= toJ; ++j) under |= row << (j * BLOCK);

            // Where the last change missed the box, the box last changed no later than the block did before it.
            const Block& block = m_blocks[static_cast<size_t>(bj) * m_blocksAcross + bi];
            newest = std::max(newest, (block.changed & under) != 0 ? block.serial : block.before);
        }
    }
    return newest;
}

template <typename Meets>
void HeightGrid::forEachSquare(const AABB& reach, const Meets& meets, std::vector<uint32_t>& out) const {
    glm::uvec2 first;
    glm::uvec2 last;
    if (!squaresUnder(reach, first, last)) return;
    const uint32_t squares = m_resolution - 1;

    const auto x = [&](uint32_t i) { return static_cast<float>(i) * m_spacing - m_half; };
    const auto height = [&](uint32_t i, uint32_t j) {
        return m_heights[static_cast<size_t>(j) * m_resolution + i];
    };
    for (uint32_t bj = first.y / BLOCK; bj <= last.y / BLOCK; ++bj) {
        for (uint32_t bi = first.x / BLOCK; bi <= last.x / BLOCK; ++bi) {
            const Block&   block = m_blocks[static_cast<size_t>(bj) * m_blocksAcross + bi];
            const uint32_t endI  = std::min((bi + 1) * BLOCK, squares);
            const uint32_t endJ  = std::min((bj + 1) * BLOCK, squares);
            const glm::vec3 blockLow(x(bi * BLOCK), block.low, x(bj * BLOCK));
            const glm::vec3 blockHigh(x(endI), block.high, x(endJ));
            if (!meets(blockLow, blockHigh)) continue;

            for (uint32_t j = std::max(first.y, bj * BLOCK); j <= std::min(last.y, endJ - 1); ++j) {
                for (uint32_t i = std::max(first.x, bi * BLOCK); i <= std::min(last.x, endI - 1); ++i) {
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
