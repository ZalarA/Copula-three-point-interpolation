using ThreePointsCopula, Test


@testset "Next permutation" begin
    @test ThreePointsCopula.next_per([1, 2, 3]) == [1, 3, 2]
    @test ThreePointsCopula.next_per([1, 5, 2, 4, 3]) == [1, 5, 3, 2, 4]
end

@testset "All permutations" begin
    @test ThreePointsCopula.orbit([1 2 3; 1 2 3]) == Set([
        [1 2 3; 1 2 3], [1 3 2; 1 3 2], 
        [2 1 3; 2 1 3], [2 3 1; 2 3 1],
        [3 1 2; 3 1 2], [3 2 1; 3 2 1]]
    )
    @test ThreePointsCopula.orbit([1 2; 1 2; 2 1]) == Set(
        [
            [1 2; 1 2; 2 1], [1 2; 2 1; 1 2], [2 1; 1 2; 1 2],
            [1 2; 2 1; 2 1], [2 1; 1 2; 2 1], [2 1; 2 1; 1 2] 
        ])
end