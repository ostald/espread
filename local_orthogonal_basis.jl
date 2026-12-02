using LinearAlgebra

function local_orthogonal_basis(vector)
    # returns a right-handed orthonormal basis (n1u, n2u, n3u), i.e. n1u × n2u = n3u,
    # with the supplied vector along the last base vector n3u
    n3u = vector/norm(vector) # the parallel base vector
    n1 = cross([1, 0, 0], vector)
    if norm(n1) < 1e-8 * norm(vector) # vector (anti)parallel to x: use y as reference
        n1 = cross([0, 1, 0], vector)
    end
    n1u = n1/norm(n1)
    n2u = cross(n3u, n1u)     # unit length, since n3u ⟂ n1u
    return n1u, n2u, n3u
end
