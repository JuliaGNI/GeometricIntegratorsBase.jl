using GeometricIntegratorsBase
using Test

struct UnimplementedDG <: AbstractDiscreteGradient end

struct DummyDG <: AbstractDiscreteGradient end

function GeometricIntegratorsBase.discrete_gradient!(
        ∇̄::AbstractVector, z₀::AbstractVector, z₁::AbstractVector, ::DummyDG)
    @. ∇̄ = (z₀ + z₁) / 2
    return ∇̄
end

@testset "AbstractDiscreteGradient and discrete_gradient! exports and ownership" begin
    @test Base.isexported(GeometricIntegratorsBase, :AbstractDiscreteGradient)
    @test Base.isexported(GeometricIntegratorsBase, :discrete_gradient!)

    @test isabstracttype(AbstractDiscreteGradient)
    @test parentmodule(AbstractDiscreteGradient) === GeometricIntegratorsBase
    @test supertype(AbstractDiscreteGradient) === Any
    @test !(AbstractDiscreteGradient <: GeometricMethod)

    @test discrete_gradient! isa Function
    @test parentmodule(discrete_gradient!) === GeometricIntegratorsBase
    @test all(m -> m.module !== GeometricIntegratorsBase, methods(discrete_gradient!))
end

@testset "discrete_gradient! throws MethodError without a matching method" begin
    @test_throws r"^MethodError: no method matching discrete_gradient!\(" discrete_gradient!()
    @test_throws r"^MethodError: no method matching discrete_gradient!\(" discrete_gradient!(
        zeros(2), zeros(2), ones(2), UnimplementedDG())
end

@testset "Subtyping AbstractDiscreteGradient and extending discrete_gradient!" begin
    dg = DummyDG()
    @test dg isa AbstractDiscreteGradient
    @test !(dg isa GeometricMethod)

    z₀ = [1.5, -2.25]
    z₁ = [3.5, 0.75]
    ∇̄ = fill(NaN, 2)
    ret = discrete_gradient!(∇̄, z₀, z₁, dg)
    @test ret === ∇̄
    @test ∇̄ == [2.5, -0.75]
end

@testset "Docstrings are attached" begin
    @test !occursin("No documentation found", string(Base.Docs.doc(AbstractDiscreteGradient)))
    @test !occursin("No documentation found", string(Base.Docs.doc(discrete_gradient!)))
end
