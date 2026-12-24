//--------------------------------------------------------------------------
// <copyright file="ConstraintRoot.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using NumericsLab.Internals;
using NumericsLab.LinearAlgebra;

namespace NumericsLab.RootFinding;

/// <summary>
/// Definition of constrained types.
/// </summary>
public enum ConstraintType
{
    /// <summary>
    /// Variable is not constrained.
    /// </summary>
    NotConstrained = 0,

    /// <summary>
    /// A solution is sought where the varible is larger than zero.
    /// </summary>
    PhysicalConstraint = 1,

    /// <summary>
    /// The variable must not obtain a value less than
    /// or equal to zero during the solution process.
    /// </summary>
    AbsoluteConstraint = 2,
}

/// <summary>
/// Definition of the status types of the root finder.
/// </summary>
public enum ConstraintRootFinderStatus
{
    /// <summary>
    /// Unknown status.
    /// </summary>
    Unknown = -1,

    /// <summary>
    /// The euclidean norm of the relative errors between
    /// two sucessive iterates is in magnitude at most equal
    /// to the specified tolerance.
    /// </summary>
    Converged = 0,

    /// <summary>
    /// Improper input parameters.
    /// </summary>
    ImproperInputParameters = 1,

    /// <summary>
    /// The initial estimate of the solution does not
    /// satisfy the constraints.
    /// </summary>
    InitialGuessViolatesConstraints = 2,

    /// <summary>
    /// The number of iterations has reached the specified maximum
    /// of iterations.
    /// </summary>
    MaximumIterationsExceeded = 3,

    /// <summary>
    /// Using the continuation method, the parameter deltaTheta has
    /// reached a minimal value.
    /// </summary>
    DeltaThetaUnderflow = 4,

    /// <summary>
    /// The iteration is not making satisfactory progress or is
    /// diverging.
    /// </summary>
    Diverged = 5,
}

/// <summary>
/// This class is a C# implementation of the FORTRAN
/// subroutine CONLES (Ref.: Shacham, 1986. M. Shacham,
/// Numerical solution of constrained nonlinear equations.
/// International Journal of Numerical Methods in Engineering 23 (1986),
/// pp. 1455–1481.
/// </summary>
public static class ConstraintRoot
{
    /// <summary>
    /// Finds the root of a multidimensional function with constraints.
    /// </summary>
    /// <param name="multidimensionalFunction">The function.</param>
    /// <param name="jacobianMatrixFunction">The function providing the
    /// jacobian matrix or null.</param>
    /// <param name="initialGuess">The initial guess.</param>
    /// <param name="constraints">The constraints.</param>
    /// <param name="parameters">
    /// The parameters provided to the function.</param>
    /// <param name="maximumNumberOfIterations">
    /// The maximum number of iterations.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>A tuple containing the status, the roots, and the function results.</returns>
    public static (ConstraintRootFinderStatus Status, double[] Roots, double[] FunctionResults) FindRoot(
        MultidimensionalFunction multidimensionalFunction,
        MultidimensionalMatrixFunction? jacobianMatrixFunction,
        double[] initialGuess,
        ConstraintType[] constraints,
        double[] parameters,
        int maximumNumberOfIterations,
        double tolerance)
    {
        int dimensions = initialGuess.Length;
        if (tolerance < Math.Sqrt(MyMath.Epsilon))
        {
            tolerance = Math.Sqrt(MyMath.Epsilon);
        }

        for (int i = 0; i < dimensions; i++)
        {
            if (!MyMath.IsFinite(initialGuess[i]))
            {
                throw new ArgumentOutOfRangeException(
                    nameof(initialGuess),
                    "At least one of the initial guess values is not finite!");
            }

            if ((constraints[i] != ConstraintType.NotConstrained) &&
                (initialGuess[i] < 0.0))
            {
                throw new ArgumentOutOfRangeException(
                    nameof(initialGuess),
                    "Initial guess of constrained variable is less than 0!");
            }
        }

        NumericVector<double> initialFunctionResult = new(dimensions);
        multidimensionalFunction(initialGuess, initialFunctionResult);

        NumericVector<double> functionResult = new(initialFunctionResult);

        NumericVector<double> finalArguments = new(initialGuess);
        NumericVector<double> argumentsWithMinimumResiduals = new(initialGuess);

        double initialError = 0.0;
        for (int i = 0; i < dimensions; i++)
        {
            initialError += Math.Sqr(initialFunctionResult[i]);
        }

        double oldSum = double.MaxValue / 10000.0;
        int iteration = 0;
        double theta = 1.0;
        double alpha = 0.5;
        double deltaTheta = 1.0;
        bool generateNewTheta = false;
        int numberOfPricipalIterations = 1;

        double t = 0.0; // not initialized in original routine!
        NumericVector<double> levenbergMarquardCorrectionVector = new(dimensions); // not initialized in original routine!

        // l25:
        bool initNewSolutionAfterTestOfTheta;
        do
        {
            initNewSolutionAfterTestOfTheta = false;

            // test for minimal deltaTheta
            if (deltaTheta / 10.0 < 0.09)
            {
                return (ConstraintRootFinderStatus.Diverged, argumentsWithMinimumResiduals.ToArray(), functionResult.ToArray());
            }

            double errSum = 0.0;

            // l30:
            bool initNewSolution;
            do
            {
                initNewSolution = false;

                if (generateNewTheta)
                {
                    // initialize a new solution attempt using the
                    // continuation method and a smaller dTheta
                    theta = 1.0;
                    alpha = 0.5;
                    deltaTheta /= 10.0;
                    numberOfPricipalIterations =
                        (int)((theta / deltaTheta) + 0.1);
                    generateNewTheta = false;
                    finalArguments = new(initialGuess);

                    // test for minimal dTheta
                    if (deltaTheta < 1.0e-3)
                    {
                        return (ConstraintRootFinderStatus.DeltaThetaUnderflow, argumentsWithMinimumResiduals.ToArray(), functionResult.ToArray());
                    }
                }

                int init = 0;
                ReadOnlyNumericVector<double>? ddy = null;

                // enter the principal iteration
                int ii = 1;
                while (ii <= numberOfPricipalIterations)
                {
                    theta -= deltaTheta;
                    if (theta < 0.0)
                    {
                        theta = 0.0;
                    }

                    oldSum = double.MaxValue / 10000.0;
                    init = 0;

                    bool noconvergence;
                    do
                    {
                        noconvergence = false;
                        iteration++;
                        init++;

                        multidimensionalFunction(
                            finalArguments,
                            functionResult);

                        errSum = 0.0;
                        for (int i = 0; i < dimensions; i++)
                        {
                            double h = functionResult[i] -
                                (theta * initialFunctionResult[i]);
                            errSum += Math.Sqr(h);
                        }

                        // if the change in the residuals between iterations is
                        // too small restart solution with smaller dTheta
                        if (Math.Abs(errSum - oldSum) < 0.001 * errSum)
                        {
                            generateNewTheta = true;
                        }

                        if (init > maximumNumberOfIterations / 10.0)
                        {
                            generateNewTheta = true;
                        }

                        if (generateNewTheta)
                        {
                            initNewSolutionAfterTestOfTheta = true;
                            break;
                        }

                        // update the step length restricting parameter alpha,
                        // according to the change of the sum of square of
                        // the residuals
                        if ((errSum < 10.0 * oldSum) && (alpha < 1.0))
                        {
                            alpha *= 2.0;
                        }

                        if (errSum > oldSum)
                        {
                            alpha /= 4.0;
                        }

                        if (errSum >= 1000.0 * oldSum)
                        {
                            alpha /= 4.0;
                            for (int i = 0; i < dimensions; i++)
                            {
                                finalArguments[i] -=
                                    t * levenbergMarquardCorrectionVector[i];
                            }

                            multidimensionalFunction(
                                finalArguments,
                                functionResult);
                        }

                        if (alpha < 0.001)
                        {
                            generateNewTheta = true;
                            initNewSolutionAfterTestOfTheta = true;
                            break;

                            // goto l25;
                        }

                        oldSum = errSum;
                        if (!((theta > 0.0) || errSum > initialError))
                        {
                            // store the variables associated with the
                            // smallest sum of square of the residuals
                            // in xkeep
                            initialError = errSum;
                            argumentsWithMinimumResiduals = new(finalArguments);
                        }

                        // terminate if maximum number of iterations
                        // exceeded
                        if (iteration > maximumNumberOfIterations)
                        {
                            return (ConstraintRootFinderStatus.MaximumIterationsExceeded, argumentsWithMinimumResiduals.ToArray(), functionResult.ToArray());
                        }

                        ddy = CalculateCorrectionVector(
                            dimensions,
                            finalArguments,
                            functionResult,
                            initialFunctionResult,
                            theta,
                            alpha,
                            ref levenbergMarquardCorrectionVector,
                            multidimensionalFunction,
                            jacobianMatrixFunction);

                        // reduce the step length of the correction if any of
                        // the type 2 constraints are being violated
                        t = 1.0;
                        for (int i = 0; i < dimensions; i++)
                        {
                            double inter =
                                10.0 * Math.Abs(finalArguments[i]);
                            if (inter < 1.0)
                            {
                                inter = 1.0;
                            }

                            if (Math.Abs(levenbergMarquardCorrectionVector[i]) > 0)
                            {
                                t = Math.Min(
                                    t,
                                    Math.Abs(alpha * inter / levenbergMarquardCorrectionVector[i]));
                            }

                            if ((constraints[i] ==
                                ConstraintType.AbsoluteConstraint) &&
                                (levenbergMarquardCorrectionVector[i] < 0.0))
                            {
                                t = Math.Min(
                                    t,
                                    0.99 * Math.Abs(finalArguments[i] / levenbergMarquardCorrectionVector[i]));
                            }
                        }

                        // compute the iterate and norm of the relative errors
                        double corSum = 0.0;
                        for (int i = 0; i < dimensions; i++)
                        {
                            finalArguments[i] +=
                                t * levenbergMarquardCorrectionVector[i];
                            if (Math.Abs(finalArguments[i]) >= tolerance)
                            {
                                double h = levenbergMarquardCorrectionVector[i] /
                                    finalArguments[i];
                                corSum += Math.Sqr(h);
                            }
                            else
                            {
                                corSum += Math.Sqr(
                                    levenbergMarquardCorrectionVector[i]);
                            }
                        }

                        // test for convergence
                        if (Math.Sqrt(corSum) > tolerance)
                        {
                            // goto l60;
                            noconvergence = true;
                        }
                    }
                    while (noconvergence);

                    if (initNewSolutionAfterTestOfTheta)
                    {
                        break;
                    }

                    ii++;
                }

                if (ddy == null)
                {
                    throw new NotSupportedException();
                }

                if (initNewSolutionAfterTestOfTheta)
                {
                    break;
                }

                // test for the violation of constraints of type 1
                // and excessively large residual values; restart
                // principal iteration with smaller dTheta if needed
                multidimensionalFunction(
                    finalArguments,
                    functionResult);
                errSum = 0.0;
                for (int i = 0; i < dimensions; i++)
                {
                    if ((constraints[i] ==
                        ConstraintType.PhysicalConstraint) &&
                        (finalArguments[i] < 0.0))
                    {
                        generateNewTheta = true;
                    }

                    double h = ddy[i];
                    h = functionResult[i] / h;
                    errSum += Math.Sqr(h);
                }

                if (generateNewTheta)
                {
                    initNewSolution = true;
                }
            }
            while (initNewSolution);

            if (!initNewSolutionAfterTestOfTheta)
            {
                if (Math.Sqrt(errSum) > 10.0 * tolerance)
                {
                    generateNewTheta = true;
                    initNewSolutionAfterTestOfTheta = true;
                }
            }
        }
        while (initNewSolutionAfterTestOfTheta);

        return (ConstraintRootFinderStatus.Converged, finalArguments.ToArray(), functionResult.ToArray());
    }

    /// <summary>
    /// Calculates the correction vector.
    /// </summary>
    /// <param name="dimensions">The number of dimensions.</param>
    /// <param name="currentArguments">The current arguments.</param>
    /// <param name="currentFunctionResult">The current function result.</param>
    /// <param name="initialFunctionResult">The initial function result.</param>
    /// <param name="theta">The parameter theta.</param>
    /// <param name="alpha">The parameter alpha.</param>
    /// <param name="levenbergMarquardCorrectionVector">The levenberg marquard correction vector.</param>
    /// <param name="multidimensionalFunction">The multidimensional function.</param>
    /// <param name="jacobianMatrixFunction">The jacobian matrix function.</param>
    /// <returns>The calculated correction vector.</returns>
    private static ReadOnlyNumericVector<double> CalculateCorrectionVector(
        int dimensions,
        ReadOnlyNumericVector<double> currentArguments,
        ReadOnlyNumericVector<double> currentFunctionResult,
        ReadOnlyNumericVector<double> initialFunctionResult,
        double theta,
        double alpha,
        ref NumericVector<double> levenbergMarquardCorrectionVector,
        MultidimensionalFunction multidimensionalFunction,
        MultidimensionalMatrixFunction jacobianMatrixFunction)
    {
        // Calculate the jacobian matrix
        ReadOnlyNumericMatrix<double> dy = CalculateJacobianMatrix(
            dimensions,
            currentArguments,
            currentFunctionResult,
            multidimensionalFunction,
            jacobianMatrixFunction);

        // normalize the jacobian matrix and the vector of
        // the residuals by dividing by the value of the
        // largest partial derivatives
        double norm = 1.0;
        NumericVector<double> ddy = new(dimensions);
        for (int i = 0; i < dimensions; i++)
        {
            ddy[i] = 1.0;
            for (int j = 0; j < dimensions; j++)
            {
                ddy[i] = Math.Max(Math.Abs(dy[i, j]), ddy[i]);
            }
        }

        NumericMatrix<double> normalizedJacobianMatrix = new(dimensions, dimensions);
        for (int i = 0; i < dimensions; i++)
        {
            double h = ddy[i];
            currentFunctionResult[i] =
                -(currentFunctionResult[i] -
                (theta * initialFunctionResult[i])) / h;
            norm = Math.Max(h, norm);
            levenbergMarquardCorrectionVector[i] =
                currentFunctionResult[i];
            for (int j = 0; j < dimensions; j++)
            {
                dy[i, j] = dy[i, j] / h;
                normalizedJacobianMatrix[i, j] = dy[i, j];
            }
        }

        // solve system of linear equations to find the newton
        // correction vector
        bool singularMatrix = !LinearEquationSolver.TrySolve(
            dy,
            levenbergMarquardCorrectionVector,
            out ReadOnlyNumericVector<double> result);
        levenbergMarquardCorrectionVector = new(result);

        // test for singular matrix or excessively large
        // corrections
        bool isBig = false;
        for (int i = 0; i < dimensions; i++)
        {
            double inter = Math.Abs(currentArguments[i]);
            if (inter < 0.1)
            {
                inter = 0.1;
            }

            if (Math.Abs(levenbergMarquardCorrectionVector[i]) >
                10.0 * alpha * inter)
            {
                isBig = true;
                break;
            }
        }

        if (singularMatrix || isBig)
        {
            // compute the Levenberg-Marquard correction vector
            dy = normalizedJacobianMatrix.Clone();

            for (int i = 0; i < dimensions; i++)
            {
                for (int j = 0; j < dimensions; j++)
                {
                    double sum = 0.0;
                    for (int k = 0; k < dimensions; k++)
                    {
                        sum += dy[k, i] * dy[k, j];
                    }

                    normalizedJacobianMatrix[i, j] = sum;
                    if (i == j)
                    {
                        double h = ddy[i];
                        normalizedJacobianMatrix[i, j] =
                            (norm / h) + sum;
                    }
                }
            }

            for (int i = 0; i < dimensions; i++)
            {
                double sum = 0.0;
                for (int j = 0; j < dimensions; j++)
                {
                    sum += dy[j, i] * currentFunctionResult[j];
                }

                levenbergMarquardCorrectionVector[i] = sum;
            }

            _ = LinearEquationSolver.TrySolve(
                normalizedJacobianMatrix,
                levenbergMarquardCorrectionVector,
                out result);
            levenbergMarquardCorrectionVector = new(result);
        }

        return ddy;
    }

    /// <summary>
    /// Calculates the jacobian matrix.
    /// </summary>
    /// <returns>The calculated jacobian matrix.</returns>
    private static ReadOnlyNumericMatrix<double> CalculateJacobianMatrix(
        int dimensions,
        ReadOnlyNumericVector<double> currentArguments,
        ReadOnlyNumericVector<double> currentFunctionResult,
        MultidimensionalFunction multidimensionalFunction,
        MultidimensionalMatrixFunction? jacobianMatrixFunction)
    {
        return jacobianMatrixFunction != null
            ? jacobianMatrixFunction(currentArguments, dimensions)
            : NumericCalculationOfJacobianMatrix(dimensions, currentArguments, currentFunctionResult, multidimensionalFunction);
    }

    /// <summary>
    /// Calculates the Jacobian matrix.
    /// </summary>
    /// <returns>The Jacobian matrix.</returns>
    private static ReadOnlyNumericMatrix<double> NumericCalculationOfJacobianMatrix(
        int dimensions,
        ReadOnlyNumericVector<double> currentArguments,
        ReadOnlyNumericVector<double> currentFunctionResult,
        MultidimensionalFunction function)
    {
        NumericMatrix<double> dy = new(dimensions, dimensions);
        NumericVector<double> fddy = new(dimensions);
        NumericVector<double> arguments = new(currentArguments);
        for (int i = 0; i < dimensions; i++)
        {
            // compute the step del for the divided difference
            // approximation of the i-th row of the jacobian
            double del = Math.Max(
                Math.Abs(currentArguments[i]) * Math.Sqrt(MyMath.Epsilon),
                1.0e-10);
            arguments[i] += del;
            function(arguments, fddy);

            for (int j = 0; j < dimensions; j++)
            {
                dy[j, i] =
                    (fddy[j] - currentFunctionResult[j]) / del;
            }

            arguments[i] = currentArguments[i];
        }

        return dy;
    }
}
