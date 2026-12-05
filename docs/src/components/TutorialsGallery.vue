<script setup lang="ts">
// The tutorials as cards, by section: a thumbnail of the result, the title, the story,
// what the tutorial teaches, and its facts. Data in tutorials.ts. A thumbnail is saved by
// its page at build time: an animation, `/gallery/<id>.html`, played in an <iframe>, or else
// a figure, `/gallery/<id>.svg`; when both are missing (a page built in draft mode), the
// card shows no image.
import { onMounted, reactive, ref } from 'vue'
import { withBase } from 'vitepress'
import { sections } from './tutorials'

const missing = reactive<Record<string, boolean>>({})
const animated = reactive<Record<string, boolean>>({})
// An image that failed before the page was hydrated fired its `error` event before the
// handler existed: check every image once mounted.
const root = ref<HTMLElement | null>(null)
onMounted(() => {
  root.value?.querySelectorAll<HTMLImageElement>('img[data-id]').forEach((img) => {
    if (img.complete && img.naturalWidth === 0) missing[img.dataset.id as string] = true
  })
  // an animation, when the page saved one
  for (const section of sections) {
    for (const tu of section.tutorials) {
      fetch(withBase(`/gallery/${tu.id}.html`), { method: 'HEAD' })
        .then((r) => {
          const type = r.headers.get('content-type') || ''
          if (r.ok && type.includes('text/html')) animated[tu.id] = true
        })
        .catch(() => {})
    }
  }
})
</script>

<template>
  <div ref="root">
  <div v-for="section in sections" :key="section.title" class="tuto-section">
    <h3 class="tuto-section-title">{{ section.title }}</h3>
    <p class="tuto-section-blurb">{{ section.blurb }}</p>
    <div class="tuto-gallery">
      <a
        v-for="tu in section.tutorials"
        :key="tu.id"
        class="tuto-card"
        :href="withBase(`/tutorial-${tu.id}`)"
      >
        <div v-if="animated[tu.id]" class="tuto-card-thumb">
          <iframe
            :src="withBase(`/gallery/${tu.id}.html`)"
            :title="`An animation of the tutorial ${tu.title}`"
            tabindex="-1"
            aria-hidden="true"
            loading="lazy"
            scrolling="no"
          ></iframe>
        </div>
        <div v-else-if="!missing[tu.id]" class="tuto-card-thumb">
          <img
            :data-id="tu.id"
            :src="withBase(`/gallery/${tu.id}.svg`)"
            :alt="`A figure of the tutorial ${tu.title}`"
            loading="lazy"
            @error="missing[tu.id] = true"
          />
        </div>
        <div class="tuto-card-body">
          <div class="tuto-card-title">{{ tu.title }}</div>
          <p class="tuto-card-story">{{ tu.story }}</p>
          <p class="tuto-card-learn"><strong>You will see:</strong> {{ tu.learn }}</p>
          <div class="tuto-facts">
            <span v-for="fact in tu.facts" :key="fact" class="tuto-fact">{{ fact }}</span>
          </div>
        </div>
      </a>
    </div>
  </div>
  </div>
</template>
