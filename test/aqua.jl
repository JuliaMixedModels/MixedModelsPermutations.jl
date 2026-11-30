using Aqua
using MixedModelsPermutations
using Test

@testset "Aqua" begin
    # XXX `MixedModels.residuals(::LinearMixedModel, ::Vector)` is pirated
    Aqua.test_all(MixedModelsPermutations; piracies=(; broken=true))
end
