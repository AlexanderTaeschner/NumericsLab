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
        double result = Integration.Integrate(
            TestFunction1, null, 0.0, 10.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(10.0, result);
        result = Integration.Integrate(
            TestFunction1, null, 0.0, 10.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(10.0, result);
        result = Integration.Integrate(
            TestFunction1, null, 0.0, 10.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(10.0, result);

        result = Integration.Integrate(
            TestFunction1, null, -10.0, 0.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(10.0, result);
        result = Integration.Integrate(
            TestFunction1, null, -10.0, 0.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(10.0, result);
        result = Integration.Integrate(
            TestFunction1, null, -10.0, 0.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(10.0, result);

        result = Integration.Integrate(
            TestFunction1, null, 10.0, 0.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(-10.0, result);
        result = Integration.Integrate(
            TestFunction1, null, 10.0, 0.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(-10.0, result);
        result = Integration.Integrate(
            TestFunction1, null, 10.0, 0.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(-10.0, result);
    }

    public double TestFunction1(double argument, double[] parameter)
    {
        return 1.0;
    }

    [Fact]
    public void TestIntegration2()
    {
        double result = Integration.Integrate(
            TestFunction2, null, 0.0, 10.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(50.0, result);
        result = Integration.Integrate(
            TestFunction2, null, 0.0, 10.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(50.0, result);
        result = Integration.Integrate(
            TestFunction2, null, 0.0, 10.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(50.0, result);

        result = Integration.Integrate(
            TestFunction2, null, -10.0, 10.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(0.0, result);
        result = Integration.Integrate(
            TestFunction2, null, -10.0, 10.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(0.0, result);
        result = Integration.Integrate(
            TestFunction2, null, -10.0, 10.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(0.0, result);

        result = Integration.Integrate(
            TestFunction2, null, -10.0, 0.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(-50.0, result);
        result = Integration.Integrate(
            TestFunction2, null, -10.0, 0.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(-50.0, result);
        result = Integration.Integrate(
            TestFunction2, null, -10.0, 0.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(-50.0, result);
    }

    public double TestFunction2(double argument, double[] parameter)
    {
        return argument;
    }

    [Fact]
    public void Test2DIntegration1()
    {
        double result = Integration.Integrate(
            Test2DFunction1, null, 0.0, 10.0, 0.0, 10.0, 0.0, IntegrationMethod.TrapeziumRule);
        Assert.Equal(100.0, result);
        result = Integration.Integrate(
            Test2DFunction1, null, 0.0, 10.0, 0.0, 10.0, 0.0, IntegrationMethod.SimpsonRule);
        Assert.Equal(100.0, result);
        result = Integration.Integrate(
            Test2DFunction1, null, 0.0, 10.0, 0.0, 10.0, 0.0, IntegrationMethod.AdaptiveSimpsonRule);
        Assert.Equal(100.0, result);
    }

    public double Test2DFunction1(double argument1, double argument2, double[] parameter)
    {
        return 1.0;
    }
}
