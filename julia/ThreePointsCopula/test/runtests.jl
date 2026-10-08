using ThreePointsCopula, Test


@testset "Next permutation" begin
    @test ThreePointsCopula.next_per([1, 2, 3]) == [1, 3, 2]
    @test ThreePointsCopula.next_per([1, 5, 2, 4, 3]) == [1, 5, 3, 2, 4]
    @test ThreePointsCopula.next_per([5, 4, 3, 2, 1]) == nothing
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

@testset "Next order matrix" begin
    @test ThreePointsCopula.next_order_matrix([1 2 3; 1 2 3]) == [1 2 3; 1 3 2]
end

@testset "Next orbit" begin
    orbit = ThreePointsCopula.orbit([1 2 3; 1 2 3])
    orbit_n = ThreePointsCopula.next_orbit(orbit)
    @test length(orbit_n) == 6
    @test ThreePointsCopula.min_representative(orbit_n) == [1 2 3; 1 3 2]
end

@testset "Orbits d=2, k=3" begin
    orbits = ThreePointsCopula.order_matrix_orbits(2, 3)
    @test length(orbits) == 6
    @test ThreePointsCopula.orbit([1 2 3; 1 3 2]) ∈ orbits
    @test ThreePointsCopula.orbit([1 2 3; 3 2 1]) ∈ orbits
    rep = [ThreePointsCopula.min_representative(orbit) for orbit in orbits]
    rep = sort!(rep, by=R->vec(R'))
    @test rep == [
        [1 2 3; 1 2 3], [ 1 2 3; 1 3 2], [1 2 3; 2 1 3], 
        [1 2 3; 2 3 1], [1 2 3; 3 1 2], [1 2 3; 3 2 1]]
end

@testset "Orbits d=3, k=3" begin
    orbits = ThreePointsCopula.order_matrix_orbits(3, 3)
    @test length(orbits) == 10 
    
    rep = [ThreePointsCopula.min_representative(orbit) for orbit in orbits]
    rep = sort!(rep, by=R->vec(R'))
    @test rep[1] == [1 2 3; 1 2 3; 1 2 3]
    @test rep[end] == [1 2 3; 2 3 1; 3 1 2]
end

