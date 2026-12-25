/**
 * @file msis21.hpp
 * @brief Public atmospheric API and optional coordinate and time helpers.
 * @author Watson
 */
/**
 * @namespace msis21
 * @brief Atmospheric queries, checked SI samples and CGS compatibility interfaces.
 */

/**
 * @namespace msis21::detail
 * @brief Private translated kernels and coefficient storage used by the C++ library.
 */
#pragma once

#include "msis21/model.hpp"
#include "msis21/legacy.hpp"

// The frames target supplies these optional compatibility includes.
#ifdef MSIS21_WITH_FRAMES
#include "msis21/coordinates.hpp"
#include "msis21/eop.hpp"
#include "msis21/time_transforms.hpp"
#endif
