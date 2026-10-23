using ThreePointsCopula, Test


@testset "Next permutation" begin
    @test ThreePointsCopula.next_per([1, 2, 3]) == [1, 3, 2]
    @test ThreePointsCopula.next_per([1, 5, 2, 4, 3]) == [1, 5, 3, 2, 4]
    @test ThreePointsCopula.next_per([5, 4, 3, 2, 1]) == nothing
end

@testset "Next permutation n=3" begin
    p = [1, 2, 3]
    perms = Vector{Vector{Int}}()
    while p !== nothing
        push!(perms, p)
        p = ThreePointsCopula.next_per(p)
    end
    @test perms == [[1, 2, 3], [1, 3, 2], [2, 1, 3], [2, 3, 1], [3, 1, 2], [3, 2, 1]]
end

@testset "All permutations" begin
    @test orbit([1 2 3; 1 2 3]) == Set([
        [1 2 3; 1 2 3], [1 3 2; 1 3 2], 
        [2 1 3; 2 1 3], [2 3 1; 2 3 1],
        [3 1 2; 3 1 2], [3 2 1; 3 2 1]]
    )
    @test orbit([1 2; 1 2; 2 1]) == Set(
        [
            [1 2; 1 2; 2 1], [1 2; 2 1; 1 2], [2 1; 1 2; 1 2],
            [1 2; 2 1; 2 1], [2 1; 1 2; 2 1], [2 1; 2 1; 1 2] 
        ])
end

@testset "Next order matrix 2x3" begin
    @test ThreePointsCopula.next_order_matrix([1 2 3; 1 2 3]) == [1 2 3; 1 3 2]
end

@testset "Next order matrix 3x3" begin
    R = [1 2 3; 1 2 3; 1 2 3]
    i = 0
    while R !== nothing
        i += 1
        R = ThreePointsCopula.next_order_matrix(R)
    end
    @test i == 6^3
end


@testset "Orbits d=2, k=3" begin
    orbits = ThreePointsCopula.order_matrix_orbits(2, 3)
    @test length(orbits) == 5
    @test ThreePointsCopula.orbit([1 2 3; 1 3 2]) ∈ orbits
    @test ThreePointsCopula.orbit([1 2 3; 3 2 1]) ∈ orbits
    rep = [ThreePointsCopula.min_representative(orbit) for orbit in orbits]
    rep = sort!(rep, by=R->vec(R'))
    @test rep == [
        [1 2 3; 1 2 3], [ 1 2 3; 1 3 2], [1 2 3; 2 1 3], 
        [1 2 3; 2 3 1], [1 2 3; 3 2 1]]
end

@testset "Orbit sizes d=3, k=3" begin
  orbits = collect(ThreePointsCopula.order_matrix_orbits(3, 3))
  sort!(orbits, by=orbit->vec(ThreePointsCopula.min_representative(orbit)'))
  sizes = [length(orbit) for orbit in orbits]
  @test sizes == [6, 18, 18, 18, 18, 18, 36, 36, 36, 12]
  minimals = [ThreePointsCopula.min_representative(orbit) for orbit in orbits]
  @test minimals == [
      [1 2 3; 1 2 3; 1 2 3], [1 2 3; 1 2 3; 1 3 2], [1 2 3; 1 2 3; 2 1 3],
      [1 2 3; 1 2 3; 2 3 1], [1 2 3; 1 2 3; 3 1 2], [1 2 3; 1 2 3; 3 2 1],
      [1 2 3; 1 3 2; 2 1 3], [1 2 3; 1 3 2; 2 3 1], [1 2 3; 2 1 3; 3 1 2],
      [1 2 3; 2 3 1; 3 1 2]
      ]
end

@testset "Orbits d=3, k=3" begin
    orbits = ThreePointsCopula.order_matrix_orbits(3, 3)
    @test length(orbits) == 10 
    
    rep = [ThreePointsCopula.min_representative(orbit) for orbit in orbits]
    rep = sort!(rep, by=R->vec(R'))
    @test rep[1] == [1 2 3; 1 2 3; 1 2 3]
    @test rep[end] == [1 2 3; 2 3 1; 3 1 2]
end

@testset "Order strings" begin
    @test order_string([1 2 3; 2 3 1; 3 1 2]) == "[1 2 3; 2 3 1; 3 1 2]"
    @test order_matrix("[1 2 3; 2 3 1; 3 1 2]") == [1 2 3; 2 3 1; 3 1 2]
    @test order_matrix("1,3,2; 1,2,3") == [1 3 2; 1 2 3]
    @test order_matrix(["1 3 2", "1 2 3"]) == [1 3 2; 1 2 3]
    @test parse_orders("[1 2 3; 2 3 1]") == [[1, 2, 3], [2, 3, 1]]
    @test order_matrix([[1, 3, 2], [1, 2, 3]]) == [1 3 2; 1 2 3]
    @test_throws ErrorException order_matrix([[1, 2, 3], [1, 2]])
    R = [1:12 reverse(1:12)]'
    @test order_matrix(order_string(R)) == R              # labels with two digits
    @test_throws ErrorException order_matrix("[1 2 3; 1 2 2]")
end

@testset "Facet summary, case 2 of tab:extras" begin
    s = facet_summary("[1 2 3; 1 3 2; 2 3 1]")
    @test (s.representative, s.orbit, s.facets, s.baseline, s.additional) ==
          ("[1 2 3; 1 3 2; 2 3 1]", 36, 32, 28, 4)
    @test Set(s.additional_facets) == Set([
        "q_1+q_3-q_2\\leq \\delta_{21}+\\delta_{22}+\\delta_{32}",                  # t_22 + Δ_3
        "q_2+q_3-q_1\\leq \\delta_{12}+\\delta_{22}+\\delta_{31}+\\delta_{32}",     # t_32 + Δ_1 + Δ_2
        "q_1+q_2-q_3\\leq \\delta_{11}+\\delta_{12}",                               # t_12
        "q_1+q_2+q_3\\geq 2\\delta_{11}+\\delta_{12}+\\delta_{13}+2\\delta_{21}+\\delta_{22}+" *
        "\\delta_{23}+2\\delta_{31}+\\delta_{32}+\\delta_{33}-4"])                  # L
end


include("manuscript.jl")
