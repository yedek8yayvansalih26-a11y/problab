package com.example

import android.content.Context
import android.net.Uri
import androidx.test.core.app.ApplicationProvider
import com.example.web.ProbLabAssets
import org.junit.Assert.assertEquals
import org.junit.Assert.assertNotNull
import org.junit.Assert.assertNull
import org.junit.Test
import org.junit.runner.RunWith
import org.robolectric.RobolectricTestRunner
import org.robolectric.annotation.Config

@RunWith(RobolectricTestRunner::class)
@Config(sdk = [36])
class ExampleRobolectricTest {

  @Test
  fun `read string from context`() {
    val context = ApplicationProvider.getApplicationContext<Context>()
    val appName = context.getString(R.string.app_name)
    assertEquals("ProbLab", appName)
  }

  @Test
  fun `asset interceptor serves bundled problab html and ignores external urls`() {
    val context = ApplicationProvider.getApplicationContext<Context>()
    val response = ProbLabAssets.shouldIntercept(context, Uri.parse(ProbLabAssets.ENTRY_URL))
    assertNotNull(response)
    assertEquals("text/html", response?.mimeType)
    response?.data?.close()

    val extraJs =
      ProbLabAssets.shouldIntercept(
        context,
        Uri.parse("https://appassets.androidplatform.net/assets/problab_extra700.js"),
      )
    assertNotNull(extraJs)
    assertEquals("application/javascript", extraJs?.mimeType)
    extraJs?.data?.close()

    val external =
      ProbLabAssets.shouldIntercept(
        context,
        Uri.parse("https://cdnjs.cloudflare.com/ajax/libs/Chart.js/4.4.1/chart.umd.min.js"),
      )
    assertNull(external)

    val favicon =
      ProbLabAssets.shouldIntercept(
        context,
        Uri.parse("https://appassets.androidplatform.net/favicon.ico"),
      )
    assertNotNull(favicon)
    assertEquals(204, favicon?.statusCode)
    favicon?.data?.close()

    val traversal =
      ProbLabAssets.shouldIntercept(
        context,
        Uri.parse("https://appassets.androidplatform.net/assets/../secret.txt"),
      )
    assertNull(traversal)
  }
}
