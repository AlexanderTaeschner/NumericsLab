using NumericsLab.Integration;
using Xunit;

namespace NumericsLab.Tests;

public class IntegrationHelpersTests
{
    [Fact]
    public void PointComparesAndOrdersByFunctionValue()
    {
        Point lower = new(2.0, 1.0);
        Point higher = new(1.0, 3.0);

        Assert.True(lower < higher);
        Assert.True(higher > lower);
#pragma warning disable CS1718 // Comparison made to same variable to test operator overloads
        Assert.True(lower <= lower);
        Assert.True(higher >= higher);
#pragma warning restore CS1718 // Comparison made to same variable
        Assert.Equal(-1, lower.CompareTo(higher));
    }

    [Fact]
    public void ListOfPointsAddsAndSortsPoints()
    {
        ListOfPoints list = new();
        list.Add(new Point(2.0, 4.0));
        list.Add(new Point(-1.0, 1.0));

        list.Sort((left, right) => left.Argument.CompareTo(right.Argument));
        Point[] points = [.. list];

        Assert.Equal(-1.0, points[0].Argument);
        Assert.Equal(2.0, points[1].Argument);
    }

    [Fact]
    public void FunctionEvaluatorCachesValuesAndRecordsPoints()
    {
        int calls = 0;
        ListOfPoints list = new();
        FunctionEvaluator evaluator = new(x => { calls++; return x * x; }, list);

        Assert.Equal(9.0, evaluator.Evaluate(3.0));
        Assert.Equal(9.0, evaluator.Evaluate(3.0));

        Assert.Equal(1, calls);
        Assert.Single([.. list]);
    }

    [Fact]
    public void FunctionEvaluatorAppliesScaleFactor()
    {
        FunctionEvaluator evaluator = new(x => x + 1.0, 2.0);

        Assert.Equal(8.0, evaluator.Evaluate(3.0));
    }

    [Fact]
    public void FunctionEvaluatorVectorThrowsForOverflow()
    {
        FunctionEvaluator evaluator = new(_ => double.NaN);

        Assert.Throws<OverflowException>(() => evaluator.Evaluate([1.0, 2.0]));
    }

    [Fact]
    public void AdaptiveSimpsonIntegrationApproximatesLinearFunction()
    {
        ListOfPoints list = new();

        double integral = AdaptiveSimpsonIntegration.Integrate(x => x, 0.0, 10.0, 1.0e-8, list);

        Assert.Equal(50.0, integral, 8);
        Point[] points = [.. list];
        Assert.NotEmpty(points);
        Assert.Equal(0.0, points[0].Argument);
    }

    [Fact]
    public void FunctionEvaluatorGenerateListCreatesSortedPoints()
    {
        ListOfPoints list = FunctionEvaluator.GenerateListOfDataPoints(x => x * x, -2.0, 2.0, 1.0e-6);

        Point[] points = [.. list];
        Assert.NotEmpty(points);
        Assert.True(points[0].Argument <= points[^1].Argument);
        Assert.Equal(-2.0, points[0].Argument);
        Assert.Equal(2.0, points[^1].Argument);
    }
}
