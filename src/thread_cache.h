// Caches that belong to one thread, also when a chain runs in its own thread.
#ifndef ROBMA_THREAD_CACHE_H
#define ROBMA_THREAD_CACHE_H

#include <pthread.h>

// One T per thread, deleted when the thread ends. A thread_local object with a
// destructor does not work here: GCC on Windows releases its storage before the
// destructor runs. The pointer below has no destructor, and the key hands the
// object itself to delete.
template <class T>
T& thread_cache() {
  static const pthread_key_t key = [] {
    pthread_key_t made;
    pthread_key_create(&made, [](void* p) { delete static_cast<T*>(p); });
    return made;
  }();
  thread_local T* value = nullptr;
  if (!value) {
    value = new T();
    pthread_setspecific(key, value);
  }
  return *value;
}

#endif
