#pragma once

#include <memory>
#include <new>
#include <type_traits>
#include <utility>

// A std::allocator that skips value-initialization when constructing elements
// with no arguments (e.g.  via vector(n)).
// Intended to avoid overhead of initializing very large vectors.
//
// WARNING: elements constructed via the no-argument path are left completely
// uninitialized (indeterminate values), not zero-initialized.  Only use this
// allocator when every element is guaranteed to be written before being read.
// Reading an unwritten element is undefined behavior.
template <typename T>
struct no_init_allocator : public std::allocator<T> {
    static_assert(std::is_trivially_destructible_v<T>,
                  "no_init_allocator skips construction; T must be trivially destructible "
                  "or vector's later destruction of unconstructed elements is undefined behavior.");

    // Inherits std::allocator<T>'s constructors, so that containers
    // can use no_init_allocator as a drop-in, fully compatible allocator.
    using std::allocator<T>::allocator;

    // std::allocator_traits detects this construct() overload and calls it instead of
    // its own placement-new default, for the no-argument case (e.g.  vector::resize(n) or
    // vector(n)).  Intentionally does nothing, leaving the memory uninitialized.
    void construct(T*) noexcept {}

    // Catch-all for every other case (e.g.  push_back, emplace_back, copy/move
    // construction): std::allocator_traits calls this instead of its placement-new
    // default too, but it reproduces that default's behavior exactly.
    template <typename U, typename... Args>
    void construct(U* p, Args&&... args) {
        ::new (static_cast<void*>(p)) U(std::forward<Args>(args)...);
    }
};