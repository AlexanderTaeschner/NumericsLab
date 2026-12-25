using NumericsLab.Integration;
using Xunit;

namespace NumericsLab.Tests;

/// <summary>
/// Test of the Integration class.
/// </summary>
public class TestIntegration
{
    [Fact]
    public void TestIntegration1()
    {
        double result = IntegrationMethods.Integrate(
            TestFunction1, 0.0, 10.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(10.0, result);
        result = IntegrationMethods.Integrate(
            TestFunction1, 0.0, 10.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(10.0, result);
        result = IntegrationMethods.Integrate(
            TestFunction1, 0.0, 10.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(10.0, result);

        result = IntegrationMethods.Integrate(
            TestFunction1, -10.0, 0.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(10.0, result);
        result = IntegrationMethods.Integrate(
            TestFunction1, -10.0, 0.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(10.0, result);
        result = IntegrationMethods.Integrate(
            TestFunction1, -10.0, 0.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(10.0, result);

        result = IntegrationMethods.Integrate(
            TestFunction1, 10.0, 0.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(-10.0, result);
        result = IntegrationMethods.Integrate(
            TestFunction1, 10.0, 0.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(-10.0, result);
        result = IntegrationMethods.Integrate(
            TestFunction1, 10.0, 0.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(-10.0, result);
    }

    public static double TestFunction1(double argument) => 1.0;

    [Fact]
    public void TestIntegration2()
    {
        double result = IntegrationMethods.Integrate(
            TestFunction2, 0.0, 10.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(50.0, result);
        result = IntegrationMethods.Integrate(
            TestFunction2, 0.0, 10.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(50.0, result);
        result = IntegrationMethods.Integrate(
            TestFunction2, 0.0, 10.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(50.0, result);

        result = IntegrationMethods.Integrate(
            TestFunction2, -10.0, 10.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(0.0, result);
        result = IntegrationMethods.Integrate(
            TestFunction2, -10.0, 10.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(0.0, result);
        result = IntegrationMethods.Integrate(
            TestFunction2, -10.0, 10.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(0.0, result);

        result = IntegrationMethods.Integrate(
            TestFunction2, -10.0, 0.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(-50.0, result);
        result = IntegrationMethods.Integrate(
            TestFunction2, -10.0, 0.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(-50.0, result);
        result = IntegrationMethods.Integrate(
            TestFunction2, -10.0, 0.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(-50.0, result);
    }

    public static double TestFunction2(double argument) => argument;

    [Fact]
    public void Test2DIntegration1()
    {
        double result = IntegrationMethods.Integrate(
            Test2DFunction1, 0.0, 10.0, 0.0, 10.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(100.0, result);
        result = IntegrationMethods.Integrate(
            Test2DFunction1, 0.0, 10.0, 0.0, 10.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(100.0, result);
        result = IntegrationMethods.Integrate(
            Test2DFunction1, 0.0, 10.0, 0.0, 10.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(100.0, result);
    }

    public static double Test2DFunction1(double argument1, double argument2) => 1.0;
}
