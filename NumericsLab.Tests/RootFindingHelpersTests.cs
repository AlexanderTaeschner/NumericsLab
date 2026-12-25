using NumericsLab.Integration;
using NumericsLab.RootFinding;
using Xunit;

namespace NumericsLab.Tests;

public class RootFindingHelpersTests
{
    [Fact]
    public void TwoDimensionalLookupTableStoresAndFindsValues()
    {
        TwoDimensionalLookupTable<string, int> table = new();

        table.Add("A", "x", 10);
        table.Add("A", "y", 20);
        table.Add("B", "x", 30);

        Assert.True(table.TryGetValue("A", "x", out int x));
        Assert.Equal(10, x);
        Assert.True(table.TryGetValue("A", "y", out int y));
        Assert.Equal(20, y);
        Assert.False(table.TryGetValue("A", "z", out int missing));
        Assert.Equal(0, missing);
    }

    [Fact]
    public void TwoDimensionalLookupTableKeepsExistingValueForDuplicateKey()
    {
        TwoDimensionalLookupTable<string, int> table = new();

        table.Add("A", "x", 10);
        table.Add("A", "x", 99);

        Assert.True(table.TryGetValue("A", "x", out int value));
        Assert.Equal(10, value);
    }

    [Fact]
    public void IntervalFinderBracketReturnsAllSignChangingIntervals()
    {
        List<double>[] intervals = IntervalFinder.Bracket(x => x * x - 1.0, -2.0, 2.0, 4);

        Assert.Equal([-2.0, -1.0, 0.0, 1.0], intervals[0]);
        Assert.Equal([-1.0, 0.0, 1.0, 2.0], intervals[1]);
    }

    [Fact]
    public void IntervalFinderBracketLowestAndHighestReturnExpectedEndpoints()
    {
        List<double>[] lowest = IntervalFinder.BracketLowest(x => x * x - 1.0, -2.0, 2.0, 4);
        List<double>[] highest = IntervalFinder.BracketHighest(x => x * x - 1.0, -2.0, 2.0, 4);

        Assert.Equal(-2.0, lowest[0][0]);
        Assert.Equal(-1.0, lowest[1][0]);
        Assert.Equal(1.0, highest[0][0]);
        Assert.Equal(2.0, highest[1][0]);
    }

    [Fact]
    public void DataRangeCacheReturnsCachedArgumentForExactValue()
    {
        DataRangeCache cache = new(0.0, 0.0, 10.0, 10.0, 0.1, 0.1);
        cache.Add(5.0, 5.0);

        double[] range = cache.GetRange(5.0);

        Assert.True(range.Length >= 1);
        Assert.True(range[0] >= 0.0 && range[0] <= 10.0);
    }

    [Fact]
    public void DataRangeCacheReturnsArgumentRangeAtIntermediateValue()
    {
        DataRangeCache cache = new(0.0, 10.0, 0.1, 0.1);
        cache.Add(2.0, 8.0);
        cache.Add(4.0, 6.0);

        double[] range = cache.GetRange(7.0);

        Assert.True(range.Length >= 2);
        Assert.True(range[0] < range[1]);
    }
}
