#ifndef SPARSEVIEW_OCTREE_H
#define SPARSEVIEW_OCTREE_H

#include "common.h"
#include "geometry.h"

/* Sparse adaptive octree over the 1024^3 field.
 * Leaf nodes are 16^3 voxel bricks; homogeneous subtrees are collapsed.
 * Uniform octants are encoded as negative child values -(mat+2). */

/* Leaf and inner node.
 *   uniform_mat <  MAT_COUNT  -> homogeneous subtree of that material
 *   uniform_mat == SV_NONUNIFORM -> child[] holds 8 references
 * At leaf level a reference is a brick id; at inner levels it is the
 * flattened index of a node in the next level.
 */
#define SV_NONUNIFORM 0xFFu

typedef struct {
    uint8_t  uniform_mat;
    int32_t  child[8];
} ot_node_t;

typedef struct {
    ot_node_t *level[SV_TREE_DEPTH + 1]; /* level[d] has (N>>d)^3 entries */
    uint8_t  **bricks;                   /* non-uniform 16^3 leaf bricks */
    int        num_bricks;
    int        cap_bricks;
    size_t     node_bytes;
    size_t     brick_bytes;
} octree_t;

void     octree_build(octree_t *ot, const cage_t *c);
void     octree_free(octree_t *ot);

/* Sparse spatial query. Returns MAT_* and fills hit/openings. */
uint8_t  octree_query(const octree_t *ot, const cage_t *c, const ray_t *r,
                      hit_t *hit, uint32_t *openings);

/* Full-precision dense reference: walks every voxel along the ray. */
uint8_t  dense_query(const cage_t *c, const ray_t *r,
                     hit_t *hit, uint32_t *openings);

#endif
